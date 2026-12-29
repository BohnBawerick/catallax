"""Adds prints to a tree's refinement loop, for the diagnosis only."""
import sys
p = sys.argv[1] + '/crates/catallax-mesh/src/preview/imported.rs'
s = open(p).read()
def put(old, new):
    global s
    assert s.count(old) == 1, (s.count(old), old)
    s = s.replace(old, new)
put('pub(super) fn finish_face(', '''static TRACE: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
fn telling() -> bool { TRACE.load(std::sync::atomic::Ordering::Relaxed).is_power_of_two() }
pub(super) fn finish_face(''')
loop = '    for _ in 0..256 {\n        let mut pending' if '    for _ in 0..256 {\n        let mut pending' in s else '    loop {\n        let mut pending'
put(loop, '''    TRACE.store(0, std::sync::atomic::Ordering::Relaxed);
    let mut asked: BTreeMap<_, usize> = BTreeMap::new();
''' + loop.replace('        let mut pending', '''        TRACE.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let mut pending'''))
put('        if pending.is_empty() {\n            if triangles', '''        for key in pending.keys() { *asked.entry(*key).or_default() += 1; }
        if telling() || pending.is_empty() {
            eprintln!("ROUND {} face {} chord {} vertices {} triangles {} drawn {} pending {} again {} labels {} {}", TRACE.load(std::sync::atomic::Ordering::Relaxed),
                output.name, judge.chord, cdt.num_vertices(), cdt.num_inner_faces(), triangles.len(), pending.len(),
                asked.values().filter(|n| **n > 1).count(), labels.is_some(), EXTRA);
        }
        if pending.is_empty() {
            if triangles''')
put('EXTRA);', '''{
                #[allow(unused_mut)] let mut extra = String::new();
                /*UNTIED*/
                extra });''')
if 'untied: Option<Untied>' in s:
    put('/*UNTIED*/', 'if let Some(u) = &output.untied { extra = format!("untied fill {}", u.fill.len()); }')
coarse = '            return Ok(Found::Coarse(if off_carrier { worst.1 } else { center }));'
if coarse not in s: coarse = '            return Ok(Found::Coarse(fold.unwrap_or(missed)));'
put(coarse, '''            if telling() {
                eprintln!("  COARSE uv {:?} drawn {:?} p {:?} worst {:?} longest {} height {} off {} turned {} thin {}",
                    nodes.map(|n| n.uv), drawn, p, worst, longest, norm(normal) / longest, off_carrier, turned, thin);
            }
''' + coarse)
put('            return Ok(Found::Coarse(next));', '''            if telling() { eprintln!("  WIDE uv {:?} next {:?} reach {:?}", nodes.map(|n| n.uv), next, chart.reach()); }
            return Ok(Found::Coarse(next));''')
open(p, 'w').write(s)
