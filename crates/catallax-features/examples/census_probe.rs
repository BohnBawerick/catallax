//! Opens one STEP file and prints the weight of every body, for the census only.
use catallax_import::sha256_hex;
use catallax_import::tolerant::edit::weigh_opened;
use catallax_import::tolerant::opened::{BodyView, open_step};
use catallax_measure::weigh::{WITHIN, weigh_numerical};
use catallax_numbers::Decider;
use catallax_recipe::StepId;
use serde_json::json;

fn main() {
    let path = std::env::args().nth(1).expect("a file");
    let bytes = std::fs::read(&path).expect("the file");
    let step = StepId::new("part").expect("an id");
    let opened = match open_step(
        &bytes,
        &sha256_hex(&bytes),
        &step,
        Default::default(),
        &mut Decider::default(),
    ) {
        Ok(opened) => opened,
        Err(_) => {
            println!("{}", json!({"file": path, "weights": []}));
            return;
        }
    };
    let mut out = Vec::new();
    for i in 0..opened.bodies().len() {
        let Some(view) = opened.body(i) else {
            continue;
        };
        let dec = &mut Decider::default();
        let weight = match view {
            BodyView::Certified { model, body } => {
                catallax_measure::volume(model, body, &Default::default(), dec)
                    .ok()
                    .map(|a| {
                        [
                            0.5 * (a.value.lo.to_f64_nearest() + a.value.hi.to_f64_nearest()),
                            a.value.hi.to_f64_nearest() - a.value.lo.to_f64_nearest(),
                        ]
                    })
            }
            BodyView::Numerical(body) => weigh_numerical(body, WITHIN, dec)
                .ok()
                .map(|weight| [weight.volume.value, weight.volume.error]),
            BodyView::Tolerant { .. } => weigh_opened(&opened, i, WITHIN, dec)
                .ok()
                .map(|(weight, _)| [weight.volume.value, weight.volume.error]),
            BodyView::Surfaces { .. } => None,
        };
        out.push(json!({"index": i, "weight": weight}));
    }
    println!("{}", json!({"file": path, "weights": out}));
}
