"""One way to make an imported solid exact.

crates/catallax-import/src/build.rs builds a solid as written, on its own
surfaces, or with them fitted to each other (build/fit.rs). This check fails when
a repair that the fit replaced comes back, or when another way of opening a file
fits or places surfaces for itself.
"""

import pathlib
import re
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SOURCE = ROOT / "crates/catallax-import/src"

# Repairs of one flat, one cylinder or one number at a time.
GONE = [
    "build/refit.rs",
    "clean.rs",
    "cylinder_radius.rs",
    "planar_deviation.rs",
    "planar_incidence.rs",
]

# Names of the attempts that opening a file made one after another.
NAMES = re.compile(
    r"\b(rebuilt_retry|refit_file|keep_refit|forget_refits|refit_of|cleanup_suffices|"
    r"lacks_conics|certify_incidence|CylinderRadiusRepair|PlanarRepair\w*|SourceIncidence|"
    r"Attempt::(?:Continued|Written|Cleaned|Refitted))\b"
)
# The builder's own steps, which no caller may take for itself.
STEPS = re.compile(r"\b(?:fit::fit|fit::stands|derived::(?:place|keep))\(")


def code(path):
    """A file without its comments and its tests."""
    text = path.read_text().split("#[cfg(test)]\nmod tests {")[0]
    return re.sub(r"//[^\n]*", "", text)


class OneReading(unittest.TestCase):
    def test_what_was_replaced_stays_gone(self):
        self.assertEqual([name for name in GONE if (SOURCE / name).exists()], [])
        found = [
            f"{path.relative_to(ROOT)}: {match.group()}"
            for path in sorted((ROOT / "crates").glob("*/src/**/*.rs"))
            for match in NAMES.finditer(code(path))
        ]
        self.assertEqual(found, [], "build::build_solid fits what a file rounds")

    def test_only_the_builder_fits_and_places(self):
        found = [
            path.relative_to(SOURCE).as_posix()
            for path in sorted(SOURCE.glob("**/*.rs"))
            if STEPS.search(code(path))
        ]
        self.assertEqual(found, ["build.rs"])

    def test_it_sees_a_name_that_comes_back(self):
        self.assertTrue(NAMES.search("fn rebuilt_retry(outcome: &mut BodyOutcome) {"))
        self.assertTrue(STEPS.search("let fit = fit::fit(solid, dec)?;"))
        self.assertFalse(NAMES.search("fn strict_retry(outcome: &mut BodyOutcome) {"))


if __name__ == "__main__":
    unittest.main()
