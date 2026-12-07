pub fn first_allowance(mut accepts: impl FnMut(u64) -> bool) -> u64 {
    let mut upper = 1u64;
    while !accepts(upper) {
        upper = upper
            .checked_mul(2)
            .expect("operation never accepted an allowance");
    }
    let mut lower = 0;
    while lower < upper {
        let middle = lower + (upper - lower) / 2;
        if accepts(middle) {
            upper = middle;
        } else {
            lower = middle + 1;
        }
    }
    lower
}
