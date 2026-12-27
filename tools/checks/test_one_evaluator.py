"""One way to work out a point of a curve or surface in binary64.

crates/catallax-shapes/src/binary64 holds it: basis functions, points with their
derivatives, and the nearest point. This check fails when a file that it
replaced comes back, or when other code works out a spline from its knots.
"""

import pathlib
import re
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
CRATES = ROOT / "crates"
HOME = "catallax-shapes/src/binary64"

# Files whose evaluators were replaced.
GONE = [
    "catallax-import/src/geometry_source/enclosure.rs",
    "catallax-import/src/geometry_source/expression/compiled.rs",
    "catallax-import/src/geometry_source/expression/local.rs",
    "catallax-import/src/geometry_source/expression/range.rs",
    "catallax-import/src/geometry_source/parametric/analytic.rs",
    "catallax-import/src/tolerant/native/family_seeds.rs",
    "catallax-import/src/tolerant/plain/boxes.rs",
]

# Code that divides by the width between knots and is no evaluator of the kind
# this check is for, each with why it stays.
STAYS = {
    # Ported from SMLib and gated against it, so it keeps SMLib's own steps.
    "catallax-trace/": "tracing ported from SMLib",
    # Bernstein algebra that bounds or solves, and places no point.
    "catallax-app/src/views/spline/bernstein.rs": "coefficients of silhouette equations",
    "catallax-shapes/src/form/": "a freeform solid's own cubic patches, with interval bounds",
    "catallax-shapes/src/rational_patch/directions.rs": "bounds of directions",
    "catallax-topology/src/numerical/surface/skin/": "offset proofs on Bernstein forms",
    # Building a spline, which needs the widths and works out no point.
    "catallax-features/src/numerical_embedding/guides.rs": "speeds at the ends of a fit",
    "catallax-features/src/boolean_tolerant/geometry.rs": "bounds of a curve's slopes",
    "catallax-import/src/tolerant/edit/geom.rs": "a patch carried on past its border",
}

NAME = re.compile(
    r"\bfn\s+(casteljau|de_casteljau|de_boor|cox_de_boor|basis_functions|basis_values|"
    r"basis|find_span|knot_span|bezier_piece|blossom|polar)\b"
)
FUNCTION = re.compile(r"(?m)^(?=\s*(?:pub(?:\([^)]*\))?\s+)?(?:const\s+)?fn\s)")
# A difference with a knot. Together with a division it is a share of a span.
KNOT = re.compile(r"\bknots?\w*\[[^\]]+\]\s*-\s*\w|-\s*(?:self\.)?\w*knots?\w*(?:\[\w\])?\[")
# Names that other work has, by the file.
NAMED = {
    "catallax-features/src/deform/source.rs": "exact jets of a deformed curve",
    "catallax-field/src/patch_distance.rs": "a distance bound with intervals",
    "catallax-shapes/src/spline_fillet/": "the blend's own Bernstein basis",
    "catallax-shapes/src/tessellation/": "rational tessellation",
}


def functions(text):
    """The functions of a file without its tests, each with its text."""
    tests = text.find("#[cfg(test)]\nmod tests")
    code = text if tests < 0 else text[:tests]
    code = re.sub(r"//[^\n]*", "", code)
    return [part for part in FUNCTION.split(code) if FUNCTION.match(part)]


def evaluators(text):
    """The functions that work a spline out from its knots in binary64."""
    found = []
    for body in functions(text):
        by_knots = KNOT.search(body) and "/" in body
        if "f64" in body and (by_knots or NAME.search(body)):
            found.append(re.search(r"\bfn\s+(\S+?)[<(]", body).group(1))
    return found


class OneEvaluator(unittest.TestCase):
    def test_what_was_replaced_stays_gone(self):
        back = [path for path in GONE if (CRATES / path).exists()]
        self.assertEqual(back, [], "use catallax_shapes::binary64 instead")

    def test_no_other_code_works_out_a_spline(self):
        allowed = (HOME, *STAYS, *NAMED)
        found = []
        for path in sorted(CRATES.glob("*/src/**/*.rs")):
            place = path.relative_to(CRATES).as_posix()
            if place.startswith(allowed) or place.endswith("/tests.rs"):
                continue
            found += [f"{place}: {name}" for name in evaluators(path.read_text())]
        self.assertEqual(found, [], "use catallax_shapes::binary64 instead")

    def test_the_list_of_what_stays_is_no_longer_than_it_has_to_be(self):
        for place in (*STAYS, *NAMED):
            with self.subTest(place):
                own = CRATES / place
                files = sorted(own.glob("**/*.rs")) if own.is_dir() else [own]
                self.assertTrue(any(evaluators(file.read_text()) for file in files))

    def test_it_sees_an_evaluator(self):
        planted = """
fn share(knots: &[f64], i: usize, t: f64) -> f64 {
    (t - knots[i]) / (knots[i + 1] - knots[i])
}
fn casteljau(row: &mut [f64], s: f64) {}
fn count(knots: &[f64]) -> usize { knots.len() }
"""
        self.assertEqual(evaluators(planted), ["share", "casteljau"])


if __name__ == "__main__":
    unittest.main()
