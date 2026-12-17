//! P9's generated set: seeded spline sheets, each offset both ways within the
//! stated tolerance with a whole-face bound and a proof that the offset does
//! not fold. The checks at sample points evaluate the source with this
//! file's own B-spline basis, not the library's nets.

use catallax_numbers::{Ball, Decider, Rational, with_operation_budget};
use catallax_shapes::spline_tools::RationalSplineSurface;
use catallax_topology::numerical::surface::{certified_offset, certify_offset_regularity};

const SHEETS: u64 = 100;
const SEED: u64 = 0x0009_5eed;
const PRECISION: u32 = 128;
/// Work for one fold proof or one fit. The slowest fit in the set, on a
/// biquadratic net of two by two spans, takes about 0.4G.
const ALLOWANCE: u64 = 1_000_000_000;

fn q(numerator: i64, denominator: i64) -> Rational {
    Rational::from_ratio(numerator, denominator).unwrap()
}

fn ball(value: &Rational) -> Ball {
    Ball::from_rational(value, PRECISION)
}

/// A fixed linear congruential generator, so the set is the same every run.
struct Seeded(u64);

impl Seeded {
    fn next(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        self.0 >> 33
    }
    fn between(&mut self, lo: i64, hi: i64) -> i64 {
        lo + (self.next() % (hi - lo + 1) as u64) as i64
    }
}

#[derive(Clone, Debug)]
struct Sheet {
    layout: &'static str,
    degrees: [usize; 2],
    knots: [Vec<Rational>; 2],
    count: [usize; 2],
    controls: Vec<[Rational; 3]>,
    weights: Vec<Rational>,
}

fn clamped(degree: usize, inner: &[Rational]) -> Vec<Rational> {
    let mut knots = vec![q(0, 1); degree + 1];
    knots.extend(inner.iter().cloned());
    knots.extend(vec![q(1, 1); degree + 1]);
    knots
}

/// The layouts by sheet number: 48 single bicubic spans, 24 single
/// biquadratic spans (half with unequal weights), 12 bicubic nets of two by
/// two spans, 10 cubic by quadratic nets of one by two spans, and 6
/// biquadratic nets of two by two spans. The controls sit near a 20 mm grid,
/// moved up to 1/4 mm across it and up to 3/2 mm along it either way.
fn sheet(index: u64, random: &mut Seeded) -> Sheet {
    let half = || vec![q(1, 2)];
    let (layout, degrees, inner, rational): (_, [usize; 2], [Vec<Rational>; 2], _) = match index {
        0..48 => ("bicubic", [3, 3], [vec![], vec![]], false),
        48..72 => ("biquadratic", [2, 2], [vec![], vec![]], index % 2 == 1),
        72..84 => ("bicubic 2x2", [3, 3], [half(), half()], false),
        84..94 => ("cubic by quadratic 1x2", [3, 2], [vec![], half()], false),
        _ => ("biquadratic 2x2", [2, 2], [half(), half()], false),
    };
    let count = [0, 1].map(|axis| degrees[axis] + 1 + inner[axis].len());
    let mut controls = Vec::new();
    let mut weights = Vec::new();
    for i in 0..count[0] {
        for j in 0..count[1] {
            let x = &q(20 * i as i64, count[0] as i64 - 1) + &q(random.between(-4, 4), 16);
            let y = &q(20 * j as i64, count[1] as i64 - 1) + &q(random.between(-4, 4), 16);
            let z = q(random.between(-12, 12), 8);
            controls.push([x, y, z]);
            weights.push(if rational {
                q(random.between(7, 9), 8)
            } else {
                q(1, 1)
            });
        }
    }
    Sheet {
        layout: if rational {
            "rational biquadratic"
        } else {
            layout
        },
        degrees,
        knots: [0, 1].map(|axis| clamped(degrees[axis], &inner[axis])),
        count,
        controls,
        weights,
    }
}

fn source(sheet: &Sheet, dec: &Decider) -> RationalSplineSurface {
    RationalSplineSurface::new(
        sheet.degrees,
        sheet.knots.clone(),
        sheet.count,
        sheet.controls.clone(),
        sheet.weights.clone(),
        dec,
    )
    .unwrap()
}

/// Basis values and their first and second derivatives at `t`, from the
/// Cox-de Boor recursion. The degree-zero span is the last nonzero span
/// that starts at or before `t`, so values at a knot are one-sided.
fn basis(degree: usize, knots: &[Rational], count: usize, t: &Rational) -> [Vec<Rational>; 3] {
    let zero = q(0, 1);
    let span = (degree..count)
        .rev()
        .find(|&i| &knots[i] <= t && knots[i] < knots[i + 1])
        .unwrap();
    let ratio = |value: &Rational, width: Rational| {
        if width == zero {
            zero.clone()
        } else {
            value / &width
        }
    };
    let functions = knots.len() - 1;
    let mut value: Vec<Rational> = (0..functions)
        .map(|i| if i == span { q(1, 1) } else { zero.clone() })
        .collect();
    let mut first = vec![zero.clone(); functions];
    let mut second = vec![zero.clone(); functions];
    for p in 1..=degree {
        let n = functions - p;
        let scale = Rational::from_i64(p as i64);
        let mut next = [
            vec![zero.clone(); n],
            vec![zero.clone(); n],
            vec![zero.clone(); n],
        ];
        for i in 0..n {
            let left = &knots[i + p] - &knots[i];
            let right = &knots[i + p + 1] - &knots[i + 1];
            next[0][i] = &(&(t - &knots[i]) * &ratio(&value[i], left.clone()))
                + &(&(&knots[i + p + 1] - t) * &ratio(&value[i + 1], right.clone()));
            next[1][i] =
                &scale * &(&ratio(&value[i], left.clone()) - &ratio(&value[i + 1], right.clone()));
            next[2][i] = &scale * &(&ratio(&first[i], left) - &ratio(&first[i + 1], right));
        }
        let [v, d1, d2] = next;
        value = v;
        first = d1;
        second = d2;
    }
    value.truncate(count);
    first.truncate(count);
    second.truncate(count);
    [value, first, second]
}

/// The source point and its first and second derivatives at `(u, v)`:
/// `[S, S_u, S_v, S_uu, S_uv, S_vv]`, exactly.
fn jet(sheet: &Sheet, u: &Rational, v: &Rational) -> [[Rational; 3]; 6] {
    let a = basis(sheet.degrees[0], &sheet.knots[0], sheet.count[0], u);
    let b = basis(sheet.degrees[1], &sheet.knots[1], sheet.count[1], v);
    // Homogeneous sums [x, y, z, w] for each derivative order pair.
    let orders = [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)];
    let mut h = [(); 6].map(|_| [(); 4].map(|_| q(0, 1)));
    for i in 0..sheet.count[0] {
        for j in 0..sheet.count[1] {
            let k = i * sheet.count[1] + j;
            let w = &sheet.weights[k];
            let p = &sheet.controls[k];
            for (slot, (du, dv)) in orders.iter().enumerate() {
                let factor = &(&a[*du][i] * &b[*dv][j]) * w;
                for c in 0..3 {
                    h[slot][c] = &h[slot][c] + &(&factor * &p[c]);
                }
                h[slot][3] = &h[slot][3] + &factor;
            }
        }
    }
    let w = h[0][3].clone();
    let s: [Rational; 3] = std::array::from_fn(|c| &h[0][c] / &w);
    let su: [Rational; 3] = std::array::from_fn(|c| &(&h[1][c] - &(&h[1][3] * &s[c])) / &w);
    let sv: [Rational; 3] = std::array::from_fn(|c| &(&h[2][c] - &(&h[2][3] * &s[c])) / &w);
    let two = q(2, 1);
    let suu: [Rational; 3] = std::array::from_fn(|c| {
        &(&(&h[3][c] - &(&(&two * &h[1][3]) * &su[c])) - &(&h[3][3] * &s[c])) / &w
    });
    let suv: [Rational; 3] = std::array::from_fn(|c| {
        &(&(&(&h[4][c] - &(&h[1][3] * &sv[c])) - &(&h[2][3] * &su[c])) - &(&h[4][3] * &s[c])) / &w
    });
    let svv: [Rational; 3] = std::array::from_fn(|c| {
        &(&(&h[5][c] - &(&(&two * &h[2][3]) * &sv[c])) - &(&h[5][3] * &s[c])) / &w
    });
    [s, su, sv, suu, suv, svv]
}

fn cross(a: &[Rational; 3], b: &[Rational; 3]) -> [Rational; 3] {
    std::array::from_fn(|i| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        &(&a[j] * &b[k]) - &(&a[k] * &b[j])
    })
}

fn dot(a: &[Rational; 3], b: &[Rational; 3]) -> Rational {
    &(&(&a[0] * &b[0]) + &(&a[1] * &b[1])) + &(&a[2] * &b[2])
}

/// A lower bound on the smaller principal factor `1 - d k` at one point,
/// from the shape operator: `1 - d H - |d| sqrt(H^2 - K)`.
fn least_principal_factor(jet: &[[Rational; 3]; 6], distance: &Rational) -> Rational {
    let n = cross(&jet[1], &jet[2]);
    let length = ball(&dot(&n, &n)).sqrt().unwrap();
    let (e, f, g) = (
        dot(&jet[1], &jet[1]),
        dot(&jet[1], &jet[2]),
        dot(&jet[2], &jet[2]),
    );
    let form = [3, 4, 5].map(|k| ball(&dot(&jet[k], &n)).checked_div(&length).unwrap());
    let determinant = ball(&(&(&e * &g) - &(&f * &f)));
    let two = ball(&q(2, 1));
    let mean = (&(&(&ball(&e) * &form[2]) + &(&ball(&g) * &form[0]))
        - &(&two * &(&ball(&f) * &form[1])))
        .checked_div(&(&two * &determinant))
        .unwrap();
    let gauss = (&(&form[0] * &form[2]) - &(&form[1] * &form[1]))
        .checked_div(&determinant)
        .unwrap();
    // The root's upper end keeps the bound when the curvatures nearly agree.
    let spread = (&(&mean * &mean) - &gauss).hi();
    let root = if spread > q(0, 1) {
        ball(&spread).sqrt().unwrap().hi()
    } else {
        q(0, 1)
    };
    let magnitude = if *distance < q(0, 1) {
        -distance.clone()
    } else {
        distance.clone()
    };
    let one = ball(&q(1, 1));
    (&(&one - &(&ball(distance) * &mean)) - &ball(&(&magnitude * &root))).lo()
}

struct Row {
    layout: &'static str,
    error: Rational,
    fold_upper: Option<Rational>,
    fold_work: u64,
    fit_work: u64,
}

fn check(index: u64, sheet: &Sheet, distance: Rational, tolerance: &Rational) -> Row {
    let (regularity, fold_work) = with_operation_budget(ALLOWANCE, || {
        let mut dec = Decider::default();
        certify_offset_regularity(&source(sheet, &dec), &distance, &mut dec)
    });
    let regularity =
        regularity.unwrap_or_else(|refusal| panic!("sheet {index} at {distance}: {refusal:?}"));
    let (fit, work) = with_operation_budget(ALLOWANCE, || {
        let mut dec = Decider::default();
        certified_offset(&source(sheet, &dec), distance.clone(), tolerance, &mut dec)
    });
    let fit = fit.unwrap_or_else(|refusal| panic!("sheet {index} at {distance}: {refusal:?}"));
    assert!(
        !fold_work.exhausted && !work.exhausted,
        "sheet {index} at {distance}"
    );
    let bound = fit.error_upper_mm().clone();
    assert!(
        bound <= *tolerance,
        "sheet {index}: {bound} over {tolerance}"
    );
    let (lower, upper) = regularity.fold_radius_mm();
    if let Some(upper) = upper {
        assert!(
            lower < *upper,
            "sheet {index}: fold radius below the proved distance"
        );
    }
    let dec = Decider::default();
    let net = fit.net().to_surface(&mut Decider::default()).unwrap();
    let d = ball(&distance);
    for u in [q(0, 1), q(1, 5), q(1, 2), q(5, 7), q(1, 1)] {
        for v in [q(0, 1), q(1, 3), q(1, 2), q(4, 5), q(1, 1)] {
            let jet = jet(sheet, &u, &v);
            // The offset point from this file's evaluation of the source.
            let n = cross(&jet[1], &jet[2]);
            let length = ball(&dot(&n, &n)).sqrt().unwrap();
            let scale = d.checked_div(&length).unwrap();
            let fitted = fit.net().point_at(&u, &v, &dec).unwrap();
            let mut squared = ball(&q(0, 1));
            for c in 0..3 {
                let target = &ball(&jet[0][c]) + &(&ball(&n[c]) * &scale);
                squared = &squared + &(&ball(&fitted[c]) - &target).square();
            }
            assert!(
                squared.sqrt().unwrap().hi() <= bound,
                "sheet {index} at ({u}, {v}): fit off the offset by more than its bound"
            );
            // Neither principal factor vanishes or turns negative here.
            assert!(
                least_principal_factor(&jet, &distance) > q(0, 1),
                "sheet {index} folds at ({u}, {v})"
            );
            // The fitted net keeps the source's orientation: it has not folded over.
            let fitted_jet = net.jet(&ball(&u), &ball(&v), &dec).unwrap();
            let [fu, fv] = &fitted_jet.first;
            let m: [Ball; 3] = std::array::from_fn(|i| {
                let (j, k) = ((i + 1) % 3, (i + 2) % 3);
                &(&fu[j] * &fv[k]) - &(&fu[k] * &fv[j])
            });
            let agreement = (0..3).fold(ball(&q(0, 1)), |sum, i| &sum + &(&m[i] * &ball(&n[i])));
            assert!(
                agreement.lo() > q(0, 1),
                "sheet {index}: fitted normal flips at ({u}, {v})"
            );
        }
    }
    Row {
        layout: sheet.layout,
        error: bound,
        fold_upper: upper.cloned(),
        fold_work: fold_work.used,
        fit_work: work.used,
    }
}

#[test]
fn generated_sheets_offset_both_ways_within_tolerance_without_folds() {
    let tolerance = q(1, 100);
    let mut random = Seeded(SEED);
    let sheets: Vec<_> = (0..SHEETS)
        .map(|index| (index, sheet(index, &mut random)))
        .collect();
    let workers = std::thread::available_parallelism().map_or(1, |n| n.get().min(4));
    let rows: Vec<Row> = std::thread::scope(|scope| {
        let tolerance = &tolerance;
        let handles: Vec<_> = (0..workers)
            .map(|worker| {
                let sheets = &sheets;
                scope.spawn(move || {
                    let mut rows = Vec::new();
                    for (index, sheet) in sheets.iter().skip(worker).step_by(workers) {
                        for distance in [q(1, 1), q(-1, 1)] {
                            rows.push(check(*index, sheet, distance, tolerance));
                        }
                    }
                    rows
                })
            })
            .collect();
        handles
            .into_iter()
            .flat_map(|handle| handle.join().unwrap())
            .collect()
    });
    assert_eq!(rows.len() as u64, 2 * SHEETS);
    for layout in [
        "bicubic",
        "biquadratic",
        "rational biquadratic",
        "bicubic 2x2",
        "cubic by quadratic 1x2",
        "biquadratic 2x2",
    ] {
        let group: Vec<_> = rows.iter().filter(|row| row.layout == layout).collect();
        assert!(!group.is_empty(), "{layout}");
        let largest = group.iter().map(|row| row.error.clone()).max().unwrap();
        let tightest = group.iter().filter_map(|row| row.fold_upper.clone()).min();
        let fold: u64 = group.iter().map(|row| row.fold_work).max().unwrap();
        let fit: u64 = group.iter().map(|row| row.fit_work).max().unwrap();
        println!(
            "{layout}: {} offsets, largest bound {:.6} mm, tightest sampled fold radius {}, most fold work {fold}, most fit work {fit}",
            group.len(),
            largest.to_f64_nearest(),
            tightest.map_or("none".into(), |r| format!("{:.3} mm", r.to_f64_nearest())),
        );
    }
}

/// A sheet folded tighter than the offset distance refuses: a half cylinder
/// of radius 1 offset by 3/2 towards its axis.
#[test]
fn an_offset_past_the_fold_radius_refuses() {
    let mut dec = Decider::default();
    // A quarter of the unit circle as a rational quadratic, extruded 4 mm.
    let s = q(1, 1);
    let controls = vec![
        [s.clone(), q(0, 1), q(0, 1)],
        [s.clone(), q(0, 1), q(4, 1)],
        [s.clone(), s.clone(), q(0, 1)],
        [s.clone(), s.clone(), q(4, 1)],
        [q(0, 1), s.clone(), q(0, 1)],
        [q(0, 1), s.clone(), q(4, 1)],
    ];
    // Near sqrt(2)/2, so the section is close to the unit circle.
    let middle = q(70_711, 100_000);
    let weights = vec![s.clone(), s.clone(), middle.clone(), middle, s.clone(), s];
    let surface = RationalSplineSurface::new(
        [2, 1],
        [clamped(2, &[]), clamped(1, &[])],
        [3, 2],
        controls,
        weights,
        &dec,
    )
    .unwrap();
    // u runs round the circle and v along z, so u x v points away from the
    // axis: a negative distance moves towards it.
    with_operation_budget(400_000_000, || {
        assert!(certify_offset_regularity(&surface, &q(-1, 2), &mut dec).is_ok());
        let refusal = certify_offset_regularity(&surface, &q(-3, 2), &mut dec).unwrap_err();
        assert_eq!(refusal.code, "surface-body.offset-may-fold", "{refusal:?}");
        let grown = certify_offset_regularity(&surface, &q(3, 2), &mut dec).unwrap();
        assert!(grown.fold_radius_mm().1.is_none());
    });
}
