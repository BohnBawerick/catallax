//! A short decimal is read without the general arithmetic, and is the same number.

use catallax_numbers::{Integer, Rational};

/// `digits` with the point `places` from its end, as the general path builds it: the
/// digits over a power of ten, brought to lowest terms.
fn general(negative: bool, digits: &str, scale: i32) -> Rational {
    let n = Integer::parse(digits).unwrap();
    let n = Rational::from_integer(if negative { -n } else { n });
    let power = Rational::from_integer(Integer::from_i64(10).pow(scale.unsigned_abs()));
    if scale >= 0 { &n * &power } else { &n / &power }
}

/// What reading `text` counts.
fn counted(text: &str) -> u64 {
    let read = || drop(Rational::parse(text).unwrap());
    catallax_numbers::with_operation_budget(1_000_000, read)
        .1
        .uncharged
}

#[test]
fn a_short_decimal_counts_one_product_as_a_long_one_does() {
    // A limb for the digits and one below them, times the same for the power of ten.
    for text in ["0", "1.5", "-3.25E4", "0.000125"] {
        assert_eq!(counted(text), 2 * 2 + 1, "{text}");
    }
}

#[test]
fn a_decimal_of_any_length_is_its_digits_over_a_power_of_ten() {
    // Lengths on either side of the longest that fits a machine number, with digits that
    // share many twos and fives with ten, and with none.
    let seeds = [
        "0",
        "1",
        "5",
        "25",
        "1024",
        "390625",
        "999999999",
        "1234567891",
    ];
    for seed in seeds {
        for repeat in 1..=5 {
            let digits = seed.repeat(repeat);
            for places in [0, 1, 3, 12, 17, 38, 39, 45] {
                let padded = format!("{digits:0>width$}", width = places + 1);
                let (whole, fraction) = padded.split_at(padded.len() - places);
                let point = if places == 0 { "" } else { "." };
                for exponent in [-45, -38, -7, 0, 7, 20, 38, 39] {
                    for negative in [false, true] {
                        let sign = if negative { "-" } else { "" };
                        let text = format!("{sign}{whole}{point}{fraction}E{exponent}");
                        let scale = exponent - i32::try_from(places).unwrap();
                        assert_eq!(
                            Rational::parse(&text).unwrap(),
                            general(negative, &padded, scale),
                            "{text}"
                        );
                    }
                }
            }
        }
    }
}
