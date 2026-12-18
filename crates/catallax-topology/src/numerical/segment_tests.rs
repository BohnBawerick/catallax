use super::*;

#[test]
fn exact_segment_boxes_preserve_crossings_touches_overlap_and_orientation() {
    for (points, expected) in [
        ([[0, 0], [2, 0], [1, -1], [1, 1]], true),
        ([[0, 0], [2, 0], [2, 0], [3, 1]], true),
        ([[0, 0], [2, 0], [1, 0], [3, 0]], true),
        ([[0, 0], [2, 0], [3, 0], [4, 0]], false),
        ([[0, 0], [2, 0], [0, 1], [2, 1]], false),
        ([[0, 0], [4, 4], [0, 4], [1, 3]], false),
        ([[0, 0], [2, 0], [1, 0], [1, 0]], true),
        ([[0, 0], [2, 0], [3, 0], [3, 0]], false),
    ] {
        let points = points.map(|p| p.map(Rational::from_i64));
        for swap in [false, true] {
            for reverse_a in [false, true] {
                for reverse_b in [false, true] {
                    let mut a = [&points[0], &points[1]];
                    let mut b = [&points[2], &points[3]];
                    if reverse_a {
                        a.reverse();
                    }
                    if reverse_b {
                        b.reverse();
                    }
                    if swap {
                        std::mem::swap(&mut a, &mut b);
                    }
                    assert_eq!(intersects(a[0], a[1], b[0], b[1]), expected);
                }
            }
        }
    }
}

#[test]
fn sub_binary64_segment_gaps_are_not_rounded_into_contact() {
    let q = Rational::from_i64;
    let gap = Rational::parse(
        "1/100000000000000000000000000000000000000000000000000000000000000000000000000000000",
    )
    .unwrap();
    let a = [q(0), q(0)];
    let b = [q(1), q(0)];
    let c = [&q(1) + &gap, q(0)];
    let d = [q(2), q(0)];
    assert!(!intersects(&a, &b, &c, &d));
    assert!(intersects(&a, &b, &b, &d));
}

/// The first segment of a crossing pair before `limit`, by every pair, as
/// the loop check found it before its sweep.
fn every_pair(segments: &[[&[Rational; 2]; 2]], limit: usize) -> Option<usize> {
    let n = segments.len();
    for i in 0..n.min(limit) {
        for j in i + 2..n {
            if i == 0 && j == n - 1 {
                continue;
            }
            let ([a, b], [c, d]) = (segments[i], segments[j]);
            if intersects(a, b, c, d) {
                return Some(i);
            }
        }
    }
    None
}

#[test]
fn the_sweep_finds_the_first_crossing_that_every_pair_finds() {
    // A fixed linear congruential sequence: the same polygons on every run.
    let mut state: u64 = 0x2545_f491_4f6c_dd1d;
    let mut next = |range: i64| {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        ((state >> 33) as i64).rem_euclid(range)
    };
    for case in 0..300 {
        let n = 4 + case % 13;
        // A small grid gives touching and overlapping pairs as well as crossings.
        let grid = if case % 2 == 0 { 4 } else { 40 };
        let points: Vec<[Rational; 2]> = (0..n)
            .map(|_| {
                [
                    Rational::from_i64(next(grid)),
                    Rational::from_i64(next(grid)),
                ]
            })
            .collect();
        let segments: Vec<[&[Rational; 2]; 2]> =
            (0..n).map(|i| [&points[i], &points[(i + 1) % n]]).collect();
        for limit in [n, n / 2, 1] {
            let found = first_crossing(&segments, limit, &mut Decider::default()).unwrap();
            assert_eq!(
                found,
                every_pair(&segments, limit),
                "case {case}, limit {limit}"
            );
        }
    }
}

#[test]
fn a_long_band_loop_pays_for_overlapping_pairs_only() {
    let q = |n: i64, d: i64| Rational::from_ratio(n, d).unwrap();
    let count = 400;
    let mut points: Vec<[Rational; 2]> = (0..=count).map(|i| [q(i, count), q(0, 1)]).collect();
    points.extend((0..=count).rev().map(|i| [q(i, count), q(1, 1)]));
    let n = points.len();
    let segments: Vec<[&[Rational; 2]; 2]> =
        (0..n).map(|i| [&points[i], &points[(i + 1) % n]]).collect();
    let (found, work) = catallax_numbers::with_operation_budget(10_000_000, || {
        first_crossing(&segments, n, &mut Decider::default())
    });
    assert_eq!(found.unwrap(), None);
    // Every pair would charge about 320,000 times.
    assert!(work.used < 20 * n as u64, "{work:?}");
}
