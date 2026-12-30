"""One kind of solid, and one way to draw it.

Every solid is a body of the model in crates/catallax-topology, and
crates/catallax-mesh/src/preview/body.rs draws any body of it. This check fails
when something that these replaced comes back, tests and examples included.
"""

import pathlib
import re
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]

# The drawings that read an opened file for themselves.
NAMES = re.compile(r"\b(preview_tolerant_body|preview_step|StepPreview)\b")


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
        self.assertEqual(found, [], "preview_body draws a body of the model")

    def test_it_sees_a_name_that_comes_back(self):
        self.assertTrue(NAMES.search("let mesh = preview_step(bytes, &options, dec)?;"))
        self.assertFalse(NAMES.search("let mesh = preview_body(&model, body, &options, dec)?;"))


if __name__ == "__main__":
    unittest.main()
