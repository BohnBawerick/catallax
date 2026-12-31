"""Say which faces take the torn path. For finding cases only, never for a verdict."""
from pathlib import Path

path = Path("crates/catallax-import/src/tolerant/edit/sides.rs")
text = path.read_text()
old = "    if torn {\n        return Some(flat());\n    }"
new = '    if torn {\n        eprintln!("TORNFLAT face={face} thin={thin}");\n        return Some(flat());\n    }'
if text.count(old) != 1:
    raise SystemExit("torn branch not found")
path.write_text(text.replace(old, new))
