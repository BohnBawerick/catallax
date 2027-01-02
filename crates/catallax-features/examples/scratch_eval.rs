//! Scratch probe: evaluate a recipe many times and time it.
use std::time::Instant;

use catallax_features::evaluate;
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::Recipe;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let text = std::fs::read_to_string(&args[0]).unwrap();
    let recipe: Recipe = serde_json::from_str(&text).unwrap();
    let times: usize = args[1].parse().unwrap();
    let t = Instant::now();
    let mut work = 0;
    for _ in 0..times {
        let (built, used) = with_operation_budget(200_000_000, || evaluate(&recipe, &mut Decider::default()));
        assert!(built.is_ok());
        work = used.used;
    }
    println!("{:.2} ms each, work {work}", t.elapsed().as_secs_f64() * 1e3 / times as f64);
}
