"""Prints what each round finds: trace.py TREE"""
import sys
p = sys.argv[1] + '/crates/catallax-mesh/src/preview/imported.rs'
s = open(p).read()
def put(old, new):
    global s
    assert s.count(old) == 1, (s.count(old), old)
    s = s.replace(old, new)
put('pub(super) fn finish_face(', """static TRACE: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
fn telling() -> bool { let n = TRACE.load(std::sync::atomic::Ordering::Relaxed); n.is_power_of_two() || n > 1 << 40 }
pub(super) fn finish_face(""")
put('    let mut filling = Filling::default();\n    loop {\n', """    let mut filling = Filling::default();
    TRACE.store(0, std::sync::atomic::Ordering::Relaxed);
    loop {
        TRACE.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let new = filling.fresh.len();
""")
put('        let count = cdt.num_vertices();\n        if !filling.coarse.is_empty() {\n', """        let count = cdt.num_vertices();
        if telling() || filling.coarse.is_empty() {
            eprintln!("ROUND {} face {} chord {} vertices {} triangles {} new {} coarse {} creases {:?}", TRACE.load(std::sync::atomic::Ordering::Relaxed),
                output.name, judge.chord, count, cdt.num_inner_faces(), new, filling.coarse.len(), judge.folds);
        }
        if !filling.coarse.is_empty() {
""")
put('                return Err(failure("source triangle preview refinement limit reached"));', """                TRACE.store(1 << 50, std::sync::atomic::Ordering::Relaxed);
                eprintln!("STUCK face {} coarse {}", output.name, filling.coarse.len());
                filling.found.clear(); filling.turns = None;
                filling.look(&cdt, &mut judge, (&output, loops), mesh, dec)?;
                return Err(failure("source triangle preview refinement limit reached"));""")
coarse = '            return Ok(Found::Coarse(fold.unwrap_or(missed)));'
put(coarse, """            if telling() {
                eprintln!("  COARSE uv {:?} trims {:?} p {:?} worst {:?} fold {:?} longest {} height {} off {} turned {} thin {}",
                    nodes.map(|n| n.uv), sides.iter().map(on_trim).collect::<Vec<_>>(), p, worst, fold, longest, norm(normal) / longest, off_carrier, turned, thin);
            }
""" + coarse)
open(p, 'w').write(s)
