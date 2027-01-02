"""The small vector helpers of binary64 are written once.

Their one home is crates/catallax-shapes/src/float_vector.rs, offered as
catallax_shapes::binary64::vector. This check fails when another Rust file under
crates/*/src defines a free function named dot, cross, sub, add, norm or unit over
[f64; 3], unless EXCEPTIONS says why that file has its own.

It reads text, so it does not see: a function inside a module or an impl block (only
those that start a line count), a closure, a function of another name, an imported
type alias whose name is not in IMPORTED, or whether a body is a copy at all. The
crates that cannot depend on catallax-shapes have no [f64; 3] helpers today.
"""

import pathlib
import re
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
HOME = "crates/catallax-shapes/src/float_vector.rs"

# Names under which files import [f64; 3] from one another.
IMPORTED = {"V", "V3", "Xyz", "P", "D3"}

# Files with their own function, and why it is not the shared one.
EXCEPTIONS = {
    "crates/catallax-app/src/recognition.rs": "unit over libm::sqrt that returns zero where there is no length",
    "crates/catallax-app/src/views/hidden/sampled.rs": "unit returns zero where there is no length",
    "crates/catallax-boolean/src/contact/corner.rs": "unit divides by the length, the shared one multiplies by its reciprocal",
    "crates/catallax-features/src/deform.rs": "unit returns a refusal that names what has no direction",
    "crates/catallax-features/src/fillet_native.rs": "unit has a cut-off of 1e-12",
    "crates/catallax-features/src/general_sweep.rs": "unit uses libm::sqrt and returns a refusal",
    "crates/catallax-features/src/hole/start.rs": "unit tests nothing and multiplies by the reciprocal",
    "crates/catallax-field/src/printing/brep/qualification/motion_filter.rs": "unit uses the software square root and returns its input",
    "crates/catallax-import/src/geometry_source/plain_shapes.rs": "unit uses libm::sqrt, a cut-off of 1e-12 and no test for infinity",
    "crates/catallax-import/src/tolerant/reading/fit.rs": "norm by libm::hypot",
    "crates/catallax-import/src/tolerant/repair/corners/turns.rs": "unit returns its input where the shared one returns None",
    "crates/catallax-import/src/tolerant/repair/native_sewing.rs": "norm by a fold of libm::hypot",
    "crates/catallax-mesh/src/float/evaluate.rs": "unit scales by the largest number first",
    "crates/catallax-preview/src/eval/analytic.rs": "test code: unit by hypot, and catallax-shapes is a dev-dependency only",
    "crates/catallax-shapes/src/spline_fillet/numerical_analytic.rs": "unit divides and returns a refusal",
    "crates/catallax-shapes/src/spline_fillet/numerical_corner_sections.rs": "unit has a cut-off of 1e-12, divides and returns a refusal",
    "crates/catallax-step/src/measured.rs": "unit leaves a vector that is nearly of length one as it is",
}

ALIAS = re.compile(r"^\s*(?:pub(?:\([^)]*\))? )?type (\w+) = (.+);", re.M)
FUNCTION = re.compile(
    r"^(?:pub(?:\([^)]*\))? )?(?:const )?fn (dot|cross|sub|add|norm|unit)\b[^(]*\(([^)]*)\)",
    re.M,
)


def sources():
    for path in sorted((ROOT / "crates").glob("*/src/**/*.rs")):
        yield path.relative_to(ROOT).as_posix(), path.read_text()


def own_functions():
    """Each file outside the home that defines one of the names over [f64; 3]."""
    found = {}
    for path, text in sources():
        if path == HOME:
            continue
        aliases = ALIAS.findall(text)
        own = {name for name, means in aliases if means == "[f64; 3]"}
        other = {name for name, means in aliases if means != "[f64; 3]"}
        names = "|".join(sorted((IMPORTED | own) - other))
        vector = re.compile(rf":\s*&?(?:\[f64; 3\]|(?:{names})\b(?!<))")
        for name, parameters in FUNCTION.findall(text):
            if vector.search(parameters):
                found.setdefault(path, []).append(name)
    return found


class WrittenOnce(unittest.TestCase):
    def test_no_file_has_its_own_vector_helper(self):
        new = {path: names for path, names in own_functions().items() if path not in EXCEPTIONS}
        self.assertEqual(new, {}, f"take these from {HOME}")

    def test_every_exception_still_holds(self):
        stale = sorted(set(EXCEPTIONS) - set(own_functions()))
        self.assertEqual(stale, [], "these files no longer need their exception")


if __name__ == "__main__":
    unittest.main()
