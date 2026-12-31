"""Say which faces have contradicting paths. For picking files only, never for a verdict."""
from pathlib import Path

path = Path("crates/catallax-import/src/tolerant/edit/sides.rs")
text = path.read_text()
old = "    if torn && (thin || flat_torn) {\n"
new = '    if torn {\n        eprintln!("TORNFLAT face={face} thin={thin}");\n    }\n    if torn && (thin || flat_torn) {\n'
if text.count(old) != 1:
    raise SystemExit("torn branch not found")
path.write_text(text.replace(old, new))
