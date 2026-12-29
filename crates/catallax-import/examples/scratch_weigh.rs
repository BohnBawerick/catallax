//! Scratch: what each file weighs, one line of JSON for each body.
use catallax_import::tolerant::{edit::weigh_opened, opened::open_step};
use catallax_numbers::{Decider, with_operation_budget};
fn main() {
    for path in std::env::args().skip(1) {
        let bytes = std::fs::read(&path).expect("a file");
        let start = std::time::Instant::now();
        let hash = catallax_import::sha256_hex(&bytes);
        let step = catallax_recipe::StepId::new("part").expect("a name");
        let (opened, used) = with_operation_budget(20_000_000, || {
            open_step(
                &bytes,
                &hash,
                &step,
                Default::default(),
                &mut Decider::default(),
            )
        });
        let open = start.elapsed().as_secs_f64();
        let opened = match opened {
            Ok(opened) => opened,
            Err(error) => {
                println!(
                    "{}",
                    serde_json::json!({"file": path, "error": format!("{error:?}")})
                );
                continue;
            }
        };
        let exact = {
            let mut model = catallax_topology::Model::new();
            let read = catallax_import::apply(
                &mut model,
                &bytes,
                "part.step",
                &Default::default(),
                &[],
                None,
            );
            read.map_err(|e| format!("{e:?}").chars().take(160).collect::<String>())
                .and_then(|i| {
                    i.bodies
                        .iter()
                        .map(|b| {
                            catallax_measure::weigh::weigh_body(
                                &model,
                                b.1,
                                1e-9,
                                &mut Decider::default(),
                            )
                            .map(|w| w.volume.value)
                        })
                        .sum::<Result<f64, _>>()
                        .map_err(|e| e.code.to_string())
                })
        };
        for index in 0..opened.bodies().len() {
            let tier = format!("{:?}", opened.bodies()[index].tier());
            let turned = opened.turned_faces(index).len();
            let (weight, work) = with_operation_budget(20_000_000, || {
                weigh_opened(&opened, index, 1e-9, &mut Decider::default())
            });
            let row = match weight {
                Ok((w, _)) => {
                    serde_json::json!({"file": path, "body": index, "tier": tier, "turned": turned,
                    "volume": w.volume.value, "error": w.volume.error, "area": w.area.value, "area_error": w.area.error,
                    "centre": w.centroid.map(|c| c.value), "centre_error": w.centroid.map(|c| c.error)})
                }
                Err(e) => {
                    serde_json::json!({"file": path, "body": index, "tier": tier, "turned": turned,
                    "refused": e.code.to_string(), "why": e.detail.to_string()})
                }
            };
            let mut row = row;
            row["open_s"] = open.into();
            row[if exact.is_ok() {
                "exact_volume"
            } else {
                "exact_refused"
            }] = serde_json::json!(
                exact
                    .as_ref()
                    .map_or_else(|e| serde_json::json!(e), |v| serde_json::json!(v))
            );
            row["read_work"] = opened.read_work_used().into();
            row["open_work"] = used.used.into();
            row["weigh_work"] = work.used.into();
            println!("{row}");
        }
        if opened.bodies().is_empty() {
            println!("{}", serde_json::json!({"file": path, "error": "no body"}));
        }
    }
}
