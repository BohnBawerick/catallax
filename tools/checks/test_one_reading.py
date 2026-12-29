"""One way to open a file, and one way to make an imported solid exact.

crates/catallax-import/src/tolerant/opened.rs reads every body once and lets
crates/catallax-import/src/build.rs make it exact: as written, on its own
surfaces, or with them fitted to each other (build/fit.rs). This check fails when
an attempt that these replaced comes back, or when another way of opening a file
fits or places surfaces for itself.
"""

import pathlib
import re
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SOURCE = ROOT / "crates/catallax-import/src"

# Repairs of one flat, one cylinder, one edge or one gap at a time, and the queue
# that tried them.
GONE = [
    "build/refit.rs",
    "clean.rs",
    "cylinder_radius.rs",
    "deviation.rs",
    "gap.rs",
    "incidence.rs",
    "incidence_circle.rs",
    "incidence_curved.rs",
    "incidence_features.rs",
    "incidence_repair.rs",
    "incidence_straight.rs",
    "numerical/analytic/spline.rs",
    "planar_deviation.rs",
    "planar_incidence.rs",
    "repair.rs",
    "tolerant/opened/repair.rs",
]

# Names of the attempts that opening a file made one after another.
NAMES = re.compile(
    r"\b(rebuilt_retry|refit_file|keep_refit|forget_refits|refit_of|cleanup_suffices|"
    r"lacks_conics|certify_incidence|CylinderRadiusRepair|PlanarRepair\w*|SourceIncidence|"
    r"SplineFamily|OffsetFits|SourceRepair|StepImport|NumericalImport|admit_retained_definition|"
    r"open_checked_step|upgrade_native|IncidenceGap|measure_incidence|ProposalSet|propose_source|"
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
