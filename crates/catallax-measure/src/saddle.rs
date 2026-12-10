//! What a rolling saddle changes on the body under it, as integrals round the
//! ring. Rails trim two cylinders, which the engine cannot chart, so the blend is
//! read as its unfilleted base plus this change.
//!
//! The law is the one in `catallax_shapes::rolling_saddle`, in the frame of the
//! narrow cylinder: `u1` along `across`, `u2` along `C along - S axis` and `h` up
//! the narrow axis `S along + C axis`, all from its foot. The pocket between the
//! ball and the corner stands on the wide cylinder in columns along the narrow
//! axis, and it stops on the narrow cylinder, which those columns never cross. So
//! for any `g` of `(u1, u2)`,
//!
//! ```text
//! integral of g over the pocket = shadow integral of g (band h - floor)
//! ```
//!
//! where `floor` is the wide cylinder's height. `floor = (w - C u2) / S`, for
//! `w = branch sqrt(R^2 - (gap + u1)^2)`, carries `u2` only linearly, so a potential
//! in `u2` turns its shadow integral by Green's theorem into two integrals round
//! closed curves in the shadow, the wide rail's and the narrow circle. Both have
//! `u1` rational in `cos t` and `sin t` and a known `w`.
//!
//! The band is a canal surface about the centre path, so with `T` that path's unit
//! tangent, a point is `c + r e` for `e` in the normal plane from the wide contact
//! ray `A` to the narrow one `B`, and `dA = r (|c'| - r e . T') ds dt`. Rays are
//! square to `T`, so `A . T' = -A' . T`, and the law gives `A'` and `B'` directly.
//! The band is a graph over the shadow, so `|e . d| dA` is its shadow's area, and
//! `e . d` keeps the sign of `A . d`. Each integrand over `s` is a polynomial in
//! `cos s` and `sin s`, as on a rolling pipe, which leaves one integral in `t`.
//!
//! Area works the same way: each cylinder loses the strip between the input ring
//! and its rail, and on a cylinder's flat chart that strip's area is a closed
//! integral of height against angle.
//!
//! A loop does not wind round the narrow cylinder, so these columns graze the
//! wide one there. Its change takes the divergence theorem instead, in `loops`.
//!
//! A through ring's second moments take the same columns: `G`, a primitive in `h`
//! of each product of two coordinates, at the band less at the floor, whose
//! potentials in `u2` stay polynomial because `floor` is linear in `u2`.
//!
//! These enclose the exact definition. `Scope::Represented` in `junction` adds the
//! tube bound its module note derives, so its volume also holds for the carrier.

use catallax_numbers::{Ball, Decider, Integer, Rational, Refusal};
use catallax_shapes::{RPoint3, RollingSaddle, SaddleLaw, SaddleRing, Vector3};
use std::collections::BTreeMap;

use crate::integrate::{Builder, GaussRule, Program, Stop, Work};
use crate::pipe::{Primitives, Section};

#[path = "saddle/loops.rs"]
mod loops;
#[path = "saddle/sphere.rs"]
pub(crate) mod sphere;

// A fitted band's own bound is far wider than these integrals, so 96 bits leave
// room. Eight panels split the section angle's enclosure, and sixteen do not, as
// on a rolling pipe. Each further depth halves a panel that needs it.
const BITS: u32 = 96;
const PANELS: u64 = 16;
const MAX_DEPTH: u32 = 6;

/// What one band changes, before its sign: the pocket's volume and first
/// moments about the world origin, and the change of area.
#[derive(Clone)]
pub(crate) struct Change {
    pub(crate) pocket: Ball,
    pub(crate) moment: Option<[Ball; 3]>,
    pub(crate) anchored_moment: Option<[Ball; 3]>,
    local_moment: Option<[Ball; 3]>,
    pub(crate) area: Ball,
    /// The band's area, its integrated curvature bound, and its rails' length.
    pub(crate) band: Ball,
    pub(crate) turning: Ball,
    pub(crate) length: Ball,
}

fn refused(detail: &'static str) -> Refusal {
    Refusal::new("measure.unsupported-surface", detail)
}

fn stop(stop: Stop) -> Refusal {
    match stop {
        Stop::Refusal(refusal) => refusal,
        Stop::Budget => Refusal::new(
            "numbers.work-budget",
            "a saddle's integrals ran out of work",
        ),
        Stop::Split | Stop::GaugeSplit => refused("a saddle's integrand has no enclosure"),
    }
}

/// The six entries of a symmetric matrix, in the order second moments are
/// listed.
pub(crate) const PAIRS: [(usize, usize); 6] = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)];

/// Raw second moments in model axes of a region with `volume`, and
/// first moments `first` and second moments `second` (in [`PAIRS`] order)
/// about `origin` along the orthonormal `axes`. With `x = o + sum e_a u_a`,
/// the integral of `x_i x_j` is `o_i o_j V + o_i w_j + o_j w_i + sum e_ai e_bj L_ab`
/// for `w = sum e_a m_a`.
fn world_second(
    origin: &[Ball; 3],
    axes: [&[Ball; 3]; 3],
    volume: &Ball,
    first: &[Ball; 3],
    second: &[Ball; 6],
) -> [Ball; 6] {
    let local = |a: usize, c: usize| {
        let pair = (a.min(c), a.max(c));
        &second[PAIRS.iter().position(|p| *p == pair).expect("a pair")]
    };
    let shift: [Ball; 3] = std::array::from_fn(|i| {
        &(&(&axes[0][i] * &first[0]) + &(&axes[1][i] * &first[1])) + &(&axes[2][i] * &first[2])
    });
    PAIRS.map(|(i, j)| {
        let mut sum = &(&(&(&origin[i] * &origin[j]) * volume) + &(&origin[i] * &shift[j]))
            + &(&origin[j] * &shift[i]);
        for a in 0..3 {
            for c in 0..3 {
                sum = &sum + &(&(&axes[a][i] * &axes[c][j]) * local(a, c));
            }
        }
        sum
    })
}

// The property pass returns volume, band area, both wide strip integrals,
// the narrow strip, turning, rail length and optional first moments. The
// tensor pass returns volume, first moments and second moments in PAIRS order.
// A second moment integrates a height primitive at the band, less its floor
// potential in u2 around the two closed curves.
fn forms(law: &SaddleLaw, moments: bool, area: bool, seconds: bool) -> Program {
    let k = Builder::default();
    let [wide, narrow, ball, gap, c0, s0] = [
        &law.wide,
        &law.narrow,
        &law.radius,
        &law.gap,
        &law.cosine,
        &law.sine,
    ]
    .map(|value| k.exact(value));
    let [sw, sn] = law.sides.map(|side| k.k(side));
    let branch = k.k(law.branch);
    let (cos, sin) = (k.input(0), k.input(1));
    let two = k.k(2);
    let three = k.k(3);
    let big = wide + sw * ball;
    let small = narrow + sn * ball;
    let ratio = wide / big;

    // The centre path and its speed, in the narrow frame.
    let x = gap + small * cos;
    let root = (big.square() - x.square()).sqrt();
    let y = branch * root;
    let dx = -(small * sin);
    let dy = -(x * dx) / y;
    let height = (y - small * c0 * sin) / s0;
    let rise = (dy - small * c0 * cos) / s0;
    let speed = (small.square() + rise.square()).sqrt();
    let centre = [small * cos, small * sin, height];

    // The contact rays, the second axis of their plane, and the path's turning
    // along each.
    let first = [-(sw * x) / big, -(sw * c0 * y) / big, -(sw * s0 * y) / big];
    let toward = [-(sn * cos), -(sn * sin), k.k(0)];
    let cosine = first[0] * toward[0] + first[1] * toward[1] + first[2] * toward[2];
    let sine = (k.k(1) - cosine.square()).sqrt();
    let second: [_; 3] = std::array::from_fn(|i| (toward[i] - cosine * first[i]) / sine);
    let turn_first = sw * (small.square() * sin.square() + c0 * dy * small * cos + s0 * dy * rise)
        / (big * speed);
    let turn_toward = sn * small / speed;
    let turn_second = (turn_toward - cosine * turn_first) / sine;

    // The band.
    let zero = k.k(0);
    let density = Section::linear(
        ball * speed,
        -(ball.square() * turn_first),
        -(ball.square() * turn_second),
    );
    let position: [Section; 3] =
        std::array::from_fn(|i| Section::linear(centre[i], ball * first[i], ball * second[i]));
    let shadow = Section::linear(zero, first[2], second[2]).times(&density);
    let tilt = -(sw * branch);
    let angle = cosine.angle_to(sine);
    let mut primitives = Primitives {
        builder: &k,
        angle,
        cosine,
        sine,
        known: BTreeMap::new(),
    };
    let volume_band = tilt * primitives.integral(&position[2].times(&shadow));
    let moment_band = moments.then(|| {
        [
            tilt * primitives.integral(&position[0].times(&position[2]).times(&shadow)),
            tilt * primitives.integral(&position[1].times(&position[2]).times(&shadow)),
            tilt * primitives.integral(&position[2].times(&position[2]).times(&shadow)) / two,
        ]
    });
    let second_band = seconds.then(|| {
        let [u1, u2, h] = &position;
        let products = [
            u1.times(u1).times(h),
            u1.times(u2).times(h),
            u1.times(h).times(h),
            u2.times(u2).times(h),
            u2.times(h).times(h),
            h.times(h).times(h),
        ];
        let scale = [k.k(1), k.k(1), two, k.k(1), two, three];
        let mut columns = Vec::with_capacity(6);
        for (product, scale) in products.iter().zip(scale) {
            columns.push(tilt * primitives.integral(&product.times(&shadow)) / scale);
        }
        columns
    });
    let band_area = (!seconds).then(|| primitives.integral(&density));

    // The wide rail and the input ring, in the shadow. Green's theorem takes each
    // shadow integral to these two, with the rail outermost for a ball outside
    // the narrow cylinder.
    let rail_u1 = x * ratio - gap;
    let rail_w = y * ratio;
    let rail_z = (c0 * y - small * sin) / s0;
    let rail_u2 = c0 * rail_w - s0 * rail_z;
    let rail_du = dx * ratio;
    let ring_u1 = narrow * cos;
    let ring_u2 = narrow * sin;
    let ring_x = gap + ring_u1;
    let ring_root = (wide.square() - ring_x.square()).sqrt();
    let ring_w = branch * ring_root;
    let ring_du = -(narrow * sin);
    let potentials = |u1, u2, w| {
        let plain = (w * u2 - c0 * u2 * u2 / two) / s0;
        [
            plain,
            u1 * plain,
            (w * u2 * u2 / two - c0 * u2 * u2 * u2 / three) / s0,
            (w * w * u2 - w * c0 * u2 * u2 + c0 * c0 * u2 * u2 * u2 / three) / (two * s0 * s0),
        ]
    };
    let on_rail = potentials(rail_u1, rail_u2, rail_w);
    let on_ring = potentials(ring_u1, ring_u2, ring_w);
    let closed = |i: usize| sn * (on_rail[i] * rail_du - on_ring[i] * ring_du);
    // The floor terms of the second moments: with `floor = (w - C u2) / S`,
    // primitives in `u2` of `u1^2 floor`, `u1 u2 floor`, `u1 floor^2 / 2`,
    // `u2^2 floor`, `u2 floor^2 / 2` and `floor^3 / 3`.
    let second_potentials = |u1, u2, w, plain, round, up| {
        let four = k.k(4);
        let (u2_2, u2_3) = (u2 * u2, u2 * u2 * u2);
        let u2_4 = u2_2 * u2_2;
        [
            u1 * u1 * plain,
            u1 * round,
            u1 * up,
            (w * u2_3 / three - c0 * u2_4 / four) / s0,
            (w * w * u2_2 / two - two * w * c0 * u2_3 / three + c0 * c0 * u2_4 / four)
                / (two * s0 * s0),
            (w * w * w * u2 - three * w * w * c0 * u2_2 / two + w * c0 * c0 * u2_3
                - c0 * c0 * c0 * u2_4 / four)
                / (three * s0 * s0 * s0),
        ]
    };

    let mut outputs = if let Some(band_area) = band_area {
        let strips = area.then(|| {
            // The strips each cylinder loses.
            let wide_rail = wide * rail_z * dx / root;
            let ring_z = (c0 * ring_w - narrow * sin) / s0;
            let wide_ring = wide * ring_z * ring_du / ring_root;
            let narrow_strip = narrow * (height - (ring_w - c0 * narrow * sin) / s0);
            [wide_rail, wide_ring, narrow_strip]
        });

        // Smooth upper bounds for the slack, by `|v| <= (1 + |v|^2) / 2`.
        let half = |squared| (k.k(1) + squared) / two;
        let turning = ball * angle * half(turn_first.square() + turn_second.square());
        let rail_rise = (c0 * dy - small * cos) / s0;
        let length = half(ratio * ratio * (dx * dx + dy * dy) + rail_rise * rail_rise)
            + half(narrow.square() + rise.square());

        let volume = volume_band + closed(0);
        match strips {
            Some([rail, ring, strip]) => {
                vec![volume, band_area, rail, ring, strip, turning, length]
            }
            None => vec![volume, band_area, turning, length],
        }
    } else {
        vec![volume_band + closed(0)]
    };
    if let Some([along, round, up]) = moment_band {
        outputs.extend([along + closed(1), round + closed(2), up + closed(3)]);
    }
    if let Some(band) = second_band {
        let second_on_rail =
            second_potentials(rail_u1, rail_u2, rail_w, on_rail[0], on_rail[2], on_rail[3]);
        let second_on_ring =
            second_potentials(ring_u1, ring_u2, ring_w, on_ring[0], on_ring[2], on_ring[3]);
        for (i, column) in band.into_iter().enumerate() {
            outputs.push(column + sn * (second_on_rail[i] * rail_du - second_on_ring[i] * ring_du));
        }
    }
    k.finish(&outputs)
}

fn width(value: &Ball) -> Rational {
    value.hi() - value.lo()
}

fn magnitude(value: &Ball) -> Ball {
    if value.hi() < Rational::zero() {
        &Ball::from_rational(&Rational::zero(), BITS) - value
    } else {
        value.clone()
    }
}

// One panel of the turn, from `a` to `b` in units of `pi`, at its depth below the
// first panels.
struct Panel {
    a: Rational,
    b: Rational,
    depth: u32,
    values: Option<Vec<Ball>>,
}

impl Panel {
    fn halves(self) -> [Self; 2] {
        let middle = (&self.a + &self.b).mul_pow2(-1);
        [
            Self {
                a: self.a,
                b: middle.clone(),
                depth: self.depth + 1,
                values: None,
            },
            Self {
                a: middle,
                b: self.b,
                depth: self.depth + 1,
                values: None,
            },
        ]
    }
}

// Each integral over the whole turn, from the panels in order.
fn sums(panels: &[Panel], work: &mut Work) -> Result<Vec<Ball>, Stop> {
    let mut sums: Option<Vec<Ball>> = None;
    for panel in panels {
        let values = panel.values.as_ref().ok_or(Stop::Split)?;
        sums = Some(match sums {
            None => values.clone(),
            Some(sums) => sums
                .iter()
                .zip(values)
                .map(|(sum, value)| work.add(sum, value))
                .collect::<Result<_, _>>()?,
        });
    }
    let pi = work.pi()?;
    sums.ok_or(Stop::Budget)?
        .iter()
        .map(|sum| work.mul(sum, &pi))
        .collect()
}

// The integrals over the whole turn. It starts from `PANELS` equal panels and
// halves only a panel that has no enclosure, or one wider than its share of
// `target`, until the sums are no wider than `target` or the panels reach
// `MAX_DEPTH`. A loop's integrand is far harder on a few panels than on the
// rest, so halving them all would pay for the worst one everywhere.
fn integrals(
    program: &Program,
    target: &Rational,
    range: [Rational; 2],
    crossing: bool,
    keep_best: bool,
    bound_only: Option<usize>,
    work: &mut Work,
) -> Result<Vec<Ball>, Stop> {
    let count = if crossing { PANELS / 2 } else { PANELS };
    let step = (&range[1] - &range[0]) / Rational::from_integer(Integer::from_u64(count));
    let mut panels: Vec<Panel> = (0..count)
        .map(|i| {
            let a = &range[0] + &(&step * &Rational::from_integer(Integer::from_u64(i)));
            Panel {
                b: &a + &step,
                a,
                depth: 0,
                values: None,
            }
        })
        .collect();
    let rule = crossing.then(|| GaussRule::new(work)).transpose()?;
    // A panel's share, per unit of turn, with `pi < 4` for the closing product.
    let share = target.mul_pow2(-3);
    let mut best = None;
    let needs_refinement = |values: &[Ball], allowed: &Rational| {
        values
            .iter()
            .enumerate()
            .any(|(i, value)| Some(i) != bound_only && width(value) > *allowed)
    };
    loop {
        let mut next = Vec::with_capacity(panels.len());
        let mut halved = false;
        for mut panel in panels {
            if panel.values.is_none() {
                match match &rule {
                    Some(rule) => program.turning_gauss_panel(&panel.a, &panel.b, rule, work),
                    None => program.turning_panel(&panel.a, &panel.b, work),
                } {
                    Ok(values) => panel.values = Some(values),
                    Err(Stop::Split | Stop::GaugeSplit) if panel.depth < MAX_DEPTH => {
                        next.extend(panel.halves());
                        halved = true;
                        continue;
                    }
                    Err(Stop::Budget) => return best.ok_or(Stop::Budget),
                    Err(other) => return Err(other),
                }
            }
            next.push(panel);
        }
        panels = next;
        if halved {
            continue;
        }
        let found = match sums(&panels, work) {
            Ok(found) => found,
            Err(Stop::Budget) => return best.ok_or(Stop::Budget),
            Err(other) => return Err(other),
        };
        if !needs_refinement(&found, target) {
            return Ok(found);
        }
        let wide = |panel: &Panel| {
            let allowed = &share * &(&panel.b - &panel.a);
            panel.depth < MAX_DEPTH
                && panel
                    .values
                    .as_ref()
                    .is_some_and(|values| needs_refinement(values, &allowed))
        };
        if !panels.iter().any(wide) {
            return Ok(found);
        }
        if keep_best {
            best = Some(found);
        }
        panels = panels
            .into_iter()
            .flat_map(|panel| {
                if wide(&panel) {
                    panel.halves().into_iter().collect::<Vec<_>>()
                } else {
                    vec![panel]
                }
            })
            .collect();
    }
}

/// The band's change, each integral no wider than `target` where the budget
/// reaches it.
pub(crate) fn change(
    saddle: &RollingSaddle,
    target: &Rational,
    moments: bool,
    area: bool,
    anchor: Option<&RPoint3>,
    dec: &mut Decider,
) -> Result<Change, Refusal> {
    let law = saddle.definition().law();
    let program = match law.ring {
        SaddleRing::Through => forms(&law, moments, area, false),
        SaddleRing::Overlap | SaddleRing::Crossing { .. } => {
            loops::forms(&law, moments, !saddle.bound().upper.is_zero())
        }
    };
    let range = if matches!(law.ring, SaddleRing::Crossing { .. }) {
        [
            Rational::zero(),
            Rational::from_ratio(1, 2).expect("nonzero"),
        ]
    } else {
        [Rational::zero(), Rational::from_i64(2)]
    };
    let crossing = matches!(law.ring, SaddleRing::Crossing { .. });
    let target = if crossing {
        target.mul_pow2(-1)
    } else {
        target.clone()
    };
    let policy = *dec.policy();
    let bits = BITS.min(policy.max_precision_bits);
    let values = {
        let mut work = Work::new(&policy, bits, policy.max_work, dec).map_err(stop)?;
        let bound_only = (!area && matches!(law.ring, SaddleRing::Through)).then_some(1);
        integrals(
            &program, &target, range, crossing, false, bound_only, &mut work,
        )
        .and_then(|values| {
            if !crossing {
                return Ok(values);
            }
            let two = work.rational(&Rational::from_i64(2))?;
            values.iter().map(|value| work.mul(value, &two)).collect()
        })
        .map_err(stop)?
    };
    if !matches!(law.ring, SaddleRing::Through) {
        return loop_change(saddle, &law, &values, dec);
    }
    let [volume, band, rest @ ..] = values.as_slice() else {
        return Err(refused("a saddle's program has a fixed output count"));
    };
    let (area, rest) = if area {
        let [rail, ring, strip, rest @ ..] = rest else {
            return Err(refused("a saddle's program has a fixed output count"));
        };
        (
            &(band - &magnitude(&(rail - ring))) - &magnitude(strip),
            rest,
        )
    } else {
        (Ball::from_rational(&Rational::zero(), BITS), rest)
    };
    let [turning, length, moment @ ..] = rest else {
        return Err(refused("a saddle's program has a fixed output count"));
    };
    let sign = Ball::from_rational(&Rational::from_i64(law.sides[0] * law.branch), BITS);
    let pocket = volume * &sign;
    let vector = |v: &catallax_shapes::Vector3| -> Result<[Ball; 3], Refusal> {
        Ok([
            dec.enclose_at(&v.x, BITS)?,
            dec.enclose_at(&v.y, BITS)?,
            dec.enclose_at(&v.z, BITS)?,
        ])
    };
    let [across, side, axis] = [&law.across, &law.along, &law.axis].map(vector);
    let (across, side, axis) = (across?, side?, axis?);
    let (cosine, sine) = (
        dec.enclose_at(&law.cosine, BITS)?,
        dec.enclose_at(&law.sine, BITS)?,
    );
    let foot = [
        dec.enclose_at(&law.foot.x, BITS)?,
        dec.enclose_at(&law.foot.y, BITS)?,
        dec.enclose_at(&law.foot.z, BITS)?,
    ];
    let offset = anchor
        .map(|anchor| vector(&law.foot.minus(&anchor.to_real())))
        .transpose()?;
    let mut anchored_moment = None;
    let moment = moment.first_chunk::<3>().map(|[along, round, up]| {
        let local: [Ball; 3] = std::array::from_fn(|i| {
            let round_axis = &(&side[i] * &cosine) - &(&axis[i] * &sine);
            let narrow_axis = &(&side[i] * &sine) + &(&axis[i] * &cosine);
            let local = &(&(&across[i] * along) + &(&round_axis * round)) + &(&narrow_axis * up);
            &local * &sign
        });
        anchored_moment = offset
            .as_ref()
            .map(|offset| std::array::from_fn(|i| &(&offset[i] * &pocket) + &local[i]));
        std::array::from_fn(|i| &(&foot[i] * &pocket) + &local[i])
    });
    Ok(Change {
        pocket,
        moment,
        anchored_moment,
        local_moment: None,
        area,
        band: band.clone(),
        turning: turning.clone(),
        length: length.clone(),
    })
}

pub(crate) fn second_moments(
    law: &SaddleLaw,
    target: &Rational,
    anchor: &RPoint3,
    allowance: u64,
    dec: &Decider,
) -> Result<[Ball; 6], Refusal> {
    let policy = dec.policy();
    let bits = BITS.min(policy.max_precision_bits);
    if bits == 0 {
        return Err(stop(Stop::Budget));
    }
    let transform_ops = 1 + 9 + 18 + 15 + 6 * (6 + 9 * 3);
    let allowance = allowance
        .checked_sub(transform_ops * u64::from(bits.div_ceil(64)).pow(2))
        .ok_or_else(|| stop(Stop::Budget))?;
    let mut work = Work::new(policy, bits, allowance, dec).map_err(stop)?;
    let range = [Rational::zero(), Rational::from_i64(2)];
    let values = integrals(
        &forms(law, true, false, true),
        target,
        range,
        false,
        true,
        None,
        &mut work,
    )
    .map_err(stop)?;
    let [volume, u, v, h, second @ ..] = values.as_slice() else {
        return Err(refused("a saddle's program has a fixed output count"));
    };
    let second: &[Ball; 6] = second
        .try_into()
        .map_err(|_| refused("a saddle's program has a fixed output count"))?;
    let sign = Ball::from_rational(&Rational::from_i64(law.sides[0] * law.branch), bits);
    let vector = |v: &Vector3| -> Result<[Ball; 3], Refusal> {
        Ok([
            dec.enclose_at(&v.x, bits)?,
            dec.enclose_at(&v.y, bits)?,
            dec.enclose_at(&v.z, bits)?,
        ])
    };
    let across = vector(&law.across)?;
    let side = vector(&law.along)?;
    let axis = vector(&law.axis)?;
    let cosine = dec.enclose_at(&law.cosine, bits)?;
    let sine = dec.enclose_at(&law.sine, bits)?;
    let origin = vector(&law.foot.minus(&anchor.to_real()))?;
    let round_axis = std::array::from_fn(|i| &(&side[i] * &cosine) - &(&axis[i] * &sine));
    let narrow_axis = std::array::from_fn(|i| &(&side[i] * &sine) + &(&axis[i] * &cosine));
    Ok(world_second(
        &origin,
        [&across, &round_axis, &narrow_axis],
        &(volume * &sign),
        &[u * &sign, v * &sign, h * &sign],
        &second.each_ref().map(|moment| moment * &sign),
    ))
}

// A strict sign, or a refusal when the enclosure holds zero.
fn sign_of(value: &Ball) -> Result<Ball, Refusal> {
    let unit = if value.lo() > Rational::zero() {
        1
    } else if value.hi() < Rational::zero() {
        -1
    } else {
        return Err(refused("a loop's strip has no certified orientation"));
    };
    Ok(Ball::from_rational(&Rational::from_i64(unit), BITS))
}

// The loop's integrals, signed and put together as `crate::saddle::loops` says.
fn loop_change(
    saddle: &RollingSaddle,
    law: &SaddleLaw,
    values: &[Ball],
    dec: &mut Decider,
) -> Result<Change, Refusal> {
    let Some((
        [
            flux,
            band,
            wide_area,
            narrow_area,
            narrow_flux,
            turning,
            length,
        ],
        moment,
    )) = values.split_first_chunk::<{ loops::OUTPUTS }>()
    else {
        return Err(refused("a saddle's program has a fixed output count"));
    };
    let exact = |value: i64| Ball::from_rational(&Rational::from_i64(value), BITS);
    let [wide, narrow] = [&law.wide, &law.narrow].map(|value| dec.enclose_at(value, BITS));
    let (wide, narrow) = (wide?, narrow?);
    let [sw, sn] = law.sides.map(exact);
    let (kw, kn) = (sign_of(wide_area)?, sign_of(narrow_area)?);
    let wide_strip = &(&wide * wide_area) * &kw;
    let narrow_strip = &(&narrow * narrow_area) * &kn;
    let walls = &(&(&sw * &wide) * &wide_strip) + &(&(&sn * &kn) * narrow_flux);
    let pocket = (&Ball::from_rational(&Rational::zero(), BITS) - &(flux + &walls))
        .checked_div(&exact(3))
        .ok_or_else(|| refused("a loop's pocket has no certified volume"))?;
    if pocket.lo() <= Rational::zero() {
        return Err(refused("a loop's pocket has no certified volume"));
    }
    let point = |v: &catallax_shapes::Vector3| -> Result<[Ball; 3], Refusal> {
        Ok([
            dec.enclose_at(&v.x, BITS)?,
            dec.enclose_at(&v.y, BITS)?,
            dec.enclose_at(&v.z, BITS)?,
        ])
    };
    let origin = saddle
        .definition()
        .origin()
        .minus(&catallax_shapes::Point3::origin());
    let [origin, across, along, axis] = [&origin, &law.across, &law.along, &law.axis].map(point);
    let (origin, across, along, axis) = (origin?, across?, along?, axis?);
    let local_moment = match moment {
        [bx, by, bz, wx, wy, nx, ny, nz] => {
            let wide_part = &(&sw * &kw) * &wide;
            let narrow_part = &sn * &kn;
            let local = [
                &(bx - &(&wide_part * wx)) - &(&narrow_part * nx),
                &(by - &(&wide_part * wy)) - &(&narrow_part * ny),
                bz - &(&narrow_part * nz),
            ];
            Some(local)
        }
        [] => None,
        _ => return Err(refused("a saddle's program has a fixed output count")),
    };
    let moment = local_moment.as_ref().map(|local| {
        std::array::from_fn(|i| {
            let frame =
                &(&(&across[i] * &local[0]) + &(&along[i] * &local[1])) + &(&axis[i] * &local[2]);
            &(&origin[i] * &pocket) + &frame
        })
    });
    Ok(Change {
        pocket,
        moment,
        anchored_moment: None,
        local_moment,
        area: &(band - &wide_strip) - &narrow_strip,
        band: band.clone(),
        turning: turning.clone(),
        length: length.clone(),
    })
}

// Equal crossing laws differing only by these signs are related by a rigid
// reflection. At C=0 either sign can change independently; otherwise both
// must change together. These maps fix the source cylinders and the ball.
fn crossing_reflection(source: &SaddleLaw, target: &SaddleLaw) -> Option<[i64; 3]> {
    let (
        SaddleRing::Crossing {
            narrow_positive: source_narrow,
        },
        SaddleRing::Crossing {
            narrow_positive: target_narrow,
        },
    ) = (source.ring, target.ring)
    else {
        return None;
    };
    let same = |a: &catallax_numbers::Real, b: &catallax_numbers::Real| {
        a.same_definition(b)
            || a.rational_ref()
                .zip(b.rational_ref())
                .is_some_and(|(a, b)| a == b)
    };
    if source.sides != target.sides
        || !source.gap.rational_ref().is_some_and(Rational::is_zero)
        || !target.gap.rational_ref().is_some_and(Rational::is_zero)
        || ![
            (&source.wide, &target.wide),
            (&source.narrow, &target.narrow),
            (&source.radius, &target.radius),
            (&source.cosine, &target.cosine),
            (&source.sine, &target.sine),
        ]
        .into_iter()
        .all(|(a, b)| same(a, b))
    {
        return None;
    }
    let y = source.branch * target.branch;
    let z = if source_narrow == target_narrow {
        1
    } else {
        -1
    };
    if y != z && !source.cosine.rational_ref().is_some_and(Rational::is_zero) {
        return None;
    }
    Some([1, y, z])
}

impl Change {
    pub(crate) fn reflected(
        &self,
        source: &SaddleLaw,
        target: &RollingSaddle,
        dec: &Decider,
    ) -> Result<Option<Self>, Refusal> {
        dec.check_deadline()?;
        let law = target.definition().law();
        let Some(signs) = crossing_reflection(source, &law) else {
            return Ok(None);
        };
        let mut result = self.clone();
        if let Some(local) = &self.local_moment {
            let local = std::array::from_fn(|i| {
                if signs[i] < 0 {
                    &Ball::from_rational(&Rational::zero(), BITS) - &local[i]
                } else {
                    local[i].clone()
                }
            });
            let origin = target
                .definition()
                .origin()
                .minus(&catallax_shapes::Point3::origin());
            let vector = |v: &catallax_shapes::Vector3| -> Result<[Ball; 3], Refusal> {
                Ok([
                    dec.enclose_at(&v.x, BITS)?,
                    dec.enclose_at(&v.y, BITS)?,
                    dec.enclose_at(&v.z, BITS)?,
                ])
            };
            let [origin, across, along, axis] =
                [&origin, &law.across, &law.along, &law.axis].map(vector);
            let (origin, across, along, axis) = (origin?, across?, along?, axis?);
            result.moment = Some(std::array::from_fn(|i| {
                let frame = &(&(&across[i] * &local[0]) + &(&along[i] * &local[1]))
                    + &(&axis[i] * &local[2]);
                &(&origin[i] * &self.pocket) + &frame
            }));
            result.local_moment = Some(local);
        }
        dec.check_deadline()?;
        Ok(Some(result))
    }
}

#[cfg(test)]
#[path = "saddle/reflection_tests.rs"]
mod reflection_tests;
