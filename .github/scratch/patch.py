"""Prints what the edit code refuses and what filling costs. Only on the runner."""
import re
D='crates/catallax-import/src/'
def sub(path, a, b):
    s=open(path).read(); assert s.count(a)==1,(path,a,s.count(a)); open(path,'w').write(s.replace(a,b))
open(D+'lib.rs','a').write('''
#[allow(missing_docs, dead_code)]
pub(crate) fn look(text: String) {
    use std::io::Write;
    if let Ok(path) = std::env::var("LOOK_LOG") {
        let mut f = std::fs::OpenOptions::new().create(true).append(true).open(path).unwrap();
        let _ = writeln!(f, "{text}");
    }
}
''')
sub(D+'tolerant/edit/solid.rs','''    Refusal::new(code, detail)
}''','''    let detail = detail.into();
    crate::look(format!("REFUSE {code}: {detail}"));
    Refusal::new(code, detail)
}''')
sub(D+'tolerant/edit/gate.rs','''            let written = super::write::step(result, dec)?;''','''            let written = super::write::step(result, dec)?;
            if let Ok(path) = std::env::var("LOOK_LOG") {
                let name = format!("{path}-{}.step", &crate::sha256_hex(&written.bytes)[..8]);
                std::fs::write(&name, &written.bytes).unwrap();
                crate::look(format!("WRITTEN {name}"));
            }''')
O=D+'tolerant/opened.rs'
sub(O,'''    // The body in the one model is what every later step reads, so it is part of''','''    crate::look(format!("WORK admitted {}", current_operation_work().used - before));
    // The body in the one model is what every later step reads, so it is part of''')
sub(O,'''            Err(_) => dec.check_deadline_if_set()?,
        }
    }''','''            Err(why) => { crate::look(format!("NOT FILLED {why:?}")); dec.check_deadline_if_set()? }
        }
    }
    crate::look(format!("WORK filled {}", current_operation_work().used - before));''')
F=D+'tolerant/filled.rs'
sub(F,'''    let mut surfaces: BTreeMap<EntityId, Known> = BTreeMap::new();
''','''    let mut surfaces: BTreeMap<EntityId, Known> = BTreeMap::new();
    let now = || catallax_numbers::current_operation_work().used;
    let (mut read, mut drawn) = (0, 0);
    crate::look(format!("WORK spans done at {}", now()));
''')
sub(F,'''                let stored = shapes.surface(id, dec)?;
''','''                let from = now();
                let stored = shapes.surface(id, dec)?;
                read += now() - from;
''')
sub(F,'''            let steps = steps(&ring.edges, ring.orientation, &spans);
''','''            let steps = steps(&ring.edges, ring.orientation, &spans);
            let from = now();
''')
sub(F,'''            for step in &steps {
                if let Some(span) = &mut spans[step.edge] {''','''            drawn += now() - from;
            for step in &steps {
                if let Some(span) = &mut spans[step.edge] {''')
sub(F,'''    build(model, body, &corners, spans, sides, asked.stated, dec)
}''','''    crate::look(format!("WORK faces done at {} surfaces {read} copies {drawn}", now()));
    let done = build(model, body, &corners, spans, sides, asked.stated, dec);
    crate::look(format!("WORK built at {}", catallax_numbers::current_operation_work().used));
    done
}''')
sub('crates/catallax-features/tests/forms.rs','''fn opens_as_a_solid(name: &str, file: &[u8], allowance: u64) {
''','''fn opens_as_a_solid(name: &str, file: &[u8], allowance: u64) {
    std::fs::write(format!("/tmp/look/{}.step", name.replace(' ', "-")), file).unwrap();
''')
sub(D+'tolerant/edit/write.rs','''    Err(refuse(
        "tolerant.trace",
        format!(
            "an edge does not follow its face closely enough near {:?}",''','''    crate::look(format!("PATH edge {} forward {} ends {:?} range {:?} tol {:e} closed {closed:?} wrap {wrap:?} last {last:?} first {:?}", u.edge, u.forward, e.ends, e.range, e.tol, path[0]));
    crate::look(format!("PATH places {:?}", path.iter().take(6).chain(path.iter().rev().take(6)).collect::<Vec<_>>()));
    if let Some(p) = patch {
        crate::look(format!("PATH patch domain {:?} poles {:?}", p.domain(), p.poles()));
    }
    let fit = Spline::hermite(&settled(&nodes, |t| e.curve.point(inside(t))));
    for pair in nodes.windows(2).filter(|w| (w[1].t - w[0].t).abs() < 1e-4 * span).take(12) {
        crate::look(format!("PATH pair {pair:?}"));
        for s in [0.25, 0.5, 0.75] {
            let t = pair[0].t + s * (pair[1].t - pair[0].t);
            let seed: Uv = std::array::from_fn(|i| pair[0].p[i] + s * (pair[1].p[i] - pair[0].p[i]));
            let (uv, foot, p) = (fit.at(t).0, read(t, seed), e.curve.point(inside(t)));
            crate::look(format!("PATH   at {t} fit {uv:?} foot {foot:?} off foot {:e} off edge {:e}", dist(surface.point(uv), surface.point(foot)), dist(surface.point(uv), p)));
        }
    }
    Err(refuse(
        "tolerant.trace",
        format!(
            "an edge does not follow its face closely enough near {:?}",''')
