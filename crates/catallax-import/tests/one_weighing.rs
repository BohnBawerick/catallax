//! What weighing an opened body pays for once.

use catallax_import::sha256_hex;
use catallax_import::tolerant::edit::weigh_opened;
use catallax_import::tolerant::opened::{OpenedStep, open_step};
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::StepId;
use catallax_topology::numerical::DEFAULT_WORK;

fn opened() -> OpenedStep {
    let file = include_bytes!("fixtures/far/spline-barrel.step");
    let step = StepId::new("part").unwrap();
    open_step(
        file,
        &sha256_hex(file),
        &step,
        Default::default(),
        &mut Decider::default(),
    )
    .unwrap()
}

/// The work of one weighing.
fn weighed(opened: &OpenedStep, within: f64) -> u64 {
    let (weight, work) = with_operation_budget(DEFAULT_WORK, || {
        weigh_opened(opened, 0, within, &mut Decider::default())
    });
    weight.unwrap();
    work.used
}

/// The copies of the edges on the faces are laid for the first weight and let go. A
/// weight at a finer accuracy lays them again and is not charged for that.
#[test]
fn a_second_weight_does_not_pay_for_the_laid_copy_again() {
    let both = opened();
    let first = weighed(&both, 1e-3);
    let second = weighed(&both, 1e-9);
    let alone = weighed(&opened(), 1e-9);
    assert!(
        second < alone,
        "first {first}, second {second}, alone {alone}"
    );
}
