"""The editing engine has one home, and it knows no file.

crates/catallax-edit holds the working solid in binary64 and the operations on it.
It reads and writes no file: catallax-import does that, and judges what was written.
This check fails when the engine names a file format or a crate above it, and when
the map of docs/ARCHITECTURE.md names a folder that is not there or leaves an
operation out.
"""

import pathlib
import re
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
HOME = ROOT / "crates" / "catallax-edit"
MAP = ROOT / "docs" / "ARCHITECTURE.md"
OPERATIONS = ROOT / "docs" / "EXACT-OR-FITTED.md"

# Crates the engine may not depend on: each reads or writes a file, or stands above it.
ABOVE = (
    "catallax-step",
    "catallax-iges",
    "catallax-import",
    "catallax-features",
    "catallax-app",
    "catallax-mesh",
    "catallax-field",
    "catallax-cli",
)

# Names of the file side that no line of the engine may hold.
FILE_SIDE = re.compile(
    r"\b(?:catallax_step|catallax_iges|catallax_import|catallax_features"
    r"|ParsedStep|geometry_source|EditSolid|StoredSolid|OpenedStep)\b"
)


def rows(text, start):
    """The rows under the head of the first table at or after a line, as lists of cells."""
    out = []
    for line in text[text.index(start) :].splitlines():
        if line.startswith("|"):
            cells = [cell.strip() for cell in line.strip().strip("|").split("|")]
            if not set(cells[0]) <= set("-: "):
                out.append(cells)
        elif out:
            break
    return out[1:]


class OneHome(unittest.TestCase):
    def test_the_engine_depends_on_nothing_above_it(self):
        manifest = (HOME / "Cargo.toml").read_text()
        held = [name for name in ABOVE if re.search(rf"^{name}\b", manifest, re.M)]
        self.assertEqual(held, [], "catallax-edit may not depend on these")

    def test_the_engine_names_no_file_side(self):
        found = []
        for path in sorted((HOME / "src").rglob("*.rs")):
            for number, line in enumerate(path.read_text().splitlines(), 1):
                code = line.split("//")[0]
                if FILE_SIDE.search(code):
                    found.append(f"{path.relative_to(ROOT)}:{number}: {line.strip()}")
        self.assertEqual(found, [], "the editing engine reads and writes no file")

    def test_every_folder_of_the_map_is_there(self):
        table = rows(MAP.read_text(), "## Where each operation is built")
        missing = []
        for cells in table:
            for cell in cells[1:]:
                for place in re.findall(r"`(crates/[^`]+)`", cell):
                    if not (ROOT / place).exists():
                        missing.append(f"{cells[0]}: {place}")
        self.assertTrue(table, "the map has rows")
        self.assertEqual(missing, [], "the map names places that are not there")

    def test_every_operation_has_a_row(self):
        named = set()
        for cells in rows(MAP.read_text(), "## Where each operation is built"):
            named.update(re.findall(r"`([a-z_0-9]+)`", cells[0]))
        listed = {
            cells[0].strip("`")
            for cells in rows(OPERATIONS.read_text(), "| Operation | Exact |")
        }
        self.assertTrue(listed, "the table of operations has rows")
        self.assertEqual(sorted(listed - named), [], "operations the map leaves out")


if __name__ == "__main__":
    unittest.main()
