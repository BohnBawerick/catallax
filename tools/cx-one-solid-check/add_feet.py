"""Add the nearest-point check as a child module of the skin in this checkout."""
import shutil, sys
from pathlib import Path

skin = Path("crates/catallax-topology/src/numerical/surface")
(skin / "skin" / "outside_feet.rs").write_text(Path(sys.argv[1]).read_text())
with open(skin / "skin.rs", "a") as handle:
    handle.write("\n#[cfg(test)]\nmod outside_feet;\n")
