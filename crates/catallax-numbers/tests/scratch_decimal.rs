use catallax_numbers::{Integer, Rational};
#[test]
fn print_bounds() {
    let mut x = 0x2545_f491_4f6c_dd1du64;
    let mut next = move || { x ^= x << 13; x ^= x >> 7; x ^= x << 17; x };
    let mut out = String::new();
    for i in 0..200_000u64 {
        let big = |next: &mut dyn FnMut() -> u64, words: u64| {
            let mut v = Integer::from_i64((next() >> 1) as i64 >> (next() % 60));
            for _ in 1..words { v = v.mul_pow2(61) + Integer::from_i64((next() >> 3) as i64); }
            v
        };
        let mut n = big(&mut next, 1 + i % 3);
        if next() % 2 == 0 { n = -n; }
        let mut d = big(&mut next, 1 + i % 4);
        if d.is_zero() { d = Integer::one(); }
        if i % 5 == 0 { d = Integer::from_i64(10).pow((next() % 30) as u32); }
        if i % 7 == 0 { d = Integer::one().mul_pow2(next() % 90); }
        if i % 11 == 0 { n = Integer::from_i64(10).pow((next() % 30) as u32) + Integer::from_i64((next() % 3) as i64 - 1); d = Integer::from_i64(10).pow((next() % 40) as u32); }
        let Some(q) = Rational::new(n, d) else { continue };
        let digits = (next() % 30) as u32;
        let (lo, hi) = q.to_decimal_bounds(digits);
        out.push_str(&format!("{q} {digits} {lo} {hi} {:?}\n", q.to_decimal_exact()));
    }
    std::fs::write(std::env::var("OUT").unwrap(), out).unwrap();
}
