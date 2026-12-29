"""Says what the drawing of each face charges, and the chord tests: faces.py TREE"""
import re, sys
base = sys.argv[1] + '/crates/catallax-mesh/src/preview/'
USED = 'catallax_numbers::current_operation_work().used'
s = open(base + 'region.rs').read()
n = len(re.findall(r'    dec\.charge_traversal\(tests \+ chords\.len\(\) as u64\)\?;', s))
assert n == 1, n
s = s.replace('    dec.charge_traversal(tests + chords.len() as u64)?;', '    eprintln!("CROSSING chords {} tests {}", chords.len(), tests);\n    dec.charge_traversal(tests + chords.len() as u64)?;')
at = s.index('pub(super) fn draw<') if 'pub(super) fn draw<' in s else s.index('pub(super) fn draw(')
body = s.index('{\n', s.index('Refusal>', at)) + 2
s = s[:body] + '    eprintln!("DRAW {} loops {:?} used {}", region.name, region.boundaries.iter().map(Vec::len).collect::<Vec<_>>(), %s);\n' % USED + s[body:]
open(base + 'region.rs', 'w').write(s)
s = open(base + 'imported.rs').read()
at = s.index('pub(super) fn finish_face(')
body = s.index('{\n', s.index('Refusal>', at)) + 2
s = s[:body] + '    eprintln!("FINISH {} vertices {} used {}", output.name, cdt.num_vertices(), %s);\n' % USED + s[body:]
s = s.replace('        let mut pending = BTreeMap::new();', '        eprintln!("ROUND triangles {} used {}", cdt.num_inner_faces(), %s);\n        let mut pending = BTreeMap::new();' % USED, 1)
open(base + 'imported.rs', 'w').write(s)
import os
if os.path.exists(base + 'untie.rs'):
    s = open(base + 'untie.rs').read()
    a = '    dec.charge_traversal(tests + sides.len() as u64)?;'
    assert a in s
    open(base + 'untie.rs', 'w').write(s.replace(a, '    eprintln!("CUT sides {} tests {} cuts {}", sides.len(), tests, cuts.len());\n' + a))
