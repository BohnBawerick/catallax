"""Add IGES export beside the STEP save in guard_probe. Same edit on both builds."""
import sys
from pathlib import Path

path = Path(sys.argv[1])
text = path.read_text()
old_use = "use catallax_import::tolerant::edit::{EditSolid, weigh_opened};"
new_use = """use catallax_import::tolerant::edit::{
    EditSolid, IgesAppearance, weigh_opened, write_iges as write_opened_iges,
};"""
old_end = """    map.insert("reopen".into(), reopened(files, &found, chord).into());
    Value::Object(map)
}
"""
new_end = """    map.insert("reopen".into(), reopened(files, &found, chord).into());
    map.insert("iges".into(), iges_of(bodies, keep));
    Value::Object(map)
}

fn iges_code(error: &catallax_iges::IgesError) -> String {
    match error {
        catallax_iges::IgesError::Decision(refusal) => refusal.code.to_string(),
        other => format!("{other:?}").chars().take(80).collect(),
    }
}

/// One IGES file of the solids just written as STEP. A refusal is named, not dropped.
fn iges_of(bodies: &[Body<'_>], keep: &Path) -> Value {
    let solids: Vec<_> = bodies.iter().filter(|body| body.solid).collect();
    if solids.is_empty() {
        return json!({"is": "refused", "code": "not-solid"});
    }
    let dec = &mut Decider::default();
    let mut bytes = Vec::new();
    let written = (|| -> Result<(), String> {
        if let Some((opened, _)) = solids.iter().find_map(|body| body.of) {
            write_opened_iges(opened, &IgesAppearance::default(), dec, &mut bytes)
                .map_err(|error| iges_code(&error))?;
            return Ok(());
        }
        match &solids[0].view {
            BodyView::Certified { model, .. } => {
                let ids: Vec<_> = solids
                    .iter()
                    .filter_map(|body| match &body.view {
                        BodyView::Certified { body, .. } => Some(*body),
                        _ => None,
                    })
                    .collect();
                catallax_iges::write_iges(model, &ids, &Default::default(), dec, &mut bytes)
                    .map_err(|error| iges_code(&error))?;
            }
            BodyView::Numerical(body) => {
                let (model, id) = body.solid();
                catallax_iges::write_iges(model, &[id], &Default::default(), dec, &mut bytes)
                    .map_err(|error| iges_code(&error))?;
            }
            _ => return Err("no-model".to_owned()),
        }
        Ok(())
    })();
    match written {
        Ok(()) => {
            let name = format!("{}.igs", keep.display());
            if std::fs::write(&name, &bytes).is_err() {
                return json!({"is": "refused", "code": "iges.write"});
            }
            json!({"is": "written", "bytes": bytes.len(), "file": name})
        }
        Err(code) => json!({"is": "refused", "code": code}),
    }
}
"""
if text.count(old_use) != 1 or text.count(old_end) != 1:
    raise SystemExit(f"guard_probe.rs did not match: use={text.count(old_use)} end={text.count(old_end)}")
path.write_text(text.replace(old_use, new_use, 1).replace(old_end, new_end, 1))
print("patched", path)
