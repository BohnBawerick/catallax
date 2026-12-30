"""Put the old fixed micrometre back in the head, and change nothing else."""
from pathlib import Path

path = Path("crates/catallax-import/src/tolerant/edit/sides.rs")
text = path.read_text()
old = "let near = face.tol + own.tol + read.solid.edges[*other].tol + body;"
new = "let _ = (body, face.tol); let near = (own.tol + read.solid.edges[*other].tol).max(1e-3);"
if text.count(old) != 1:
    raise SystemExit("width line not found")
path.write_text(text.replace(old, new))
