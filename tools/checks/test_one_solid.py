"""One kind of solid, and one way to draw it and to read its boundary.

Every solid is a body of the model in crates/catallax-topology.
crates/catallax-mesh/src/preview/body.rs draws any body of it, and
crates/catallax-mesh/src/skin.rs reads the boundary of any for the finding of
holes. This check fails when something that these replaced comes back, tests and
examples included.
"""

import pathlib
import re
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]

# What drew an opened part or read its boundary from types of its own, and what drew an
# exact body by its own charts or by a grid.
NAMES = re.compile(
    r"\b(preview_tolerant_body|preview_step|StepPreview|TolerantSkin"
    r"|preview_mesh_body|preview_checked|shared_spline_preview"
    r"|skin_tolerant_body|skin_numerical_body|recognise_tolerant|recognise_numerical)\b"
)


def code(path):
    """A file without its comments."""
    return re.sub(r"//[^\n]*", "", path.read_text())


class OneSolid(unittest.TestCase):
    def test_what_was_replaced_stays_gone(self):
        found = [
            f"{path.relative_to(ROOT)}: {match.group()}"
            for path in sorted((ROOT / "crates").glob("**/*.rs"))
            for match in NAMES.finditer(code(path))
        ]
        self.assertEqual(found, [], "the calls that take a body of the model do this")

    def test_it_sees_a_name_that_comes_back(self):
        self.assertTrue(NAMES.search("let mesh = preview_step(bytes, &options, dec)?;"))
        self.assertFalse(NAMES.search("let mesh = preview_body(&model, body, &options, dec)?;"))


if __name__ == "__main__":
    unittest.main()
