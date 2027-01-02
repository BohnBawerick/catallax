"""The small vector helpers and the engine's distances are written once.

Their one home is crates/catallax-shapes/src/float_vector.rs, offered as
catallax_shapes::binary64::vector. This check fails when another Rust file under
crates/*/src defines a free function named dot, cross, sub, add, norm or unit over
[f64; 3], unless EXCEPTIONS says why that file has its own.

It reads text, so it does not see: a function inside a module or an impl block (only
those that start a line count), a closure, a function of another name, an imported
type alias whose name is not in IMPORTED, or whether a body is a copy at all. The
crates that cannot depend on catallax-shapes have no [f64; 3] helpers today.

The dot and cross products over arrays of exact and enclosing numbers (Rational,
Real, Ball, Interval) have their home in crates/catallax-numbers/src/vector.rs,
offered as catallax_numbers::vector. This check fails when another Rust file under
crates/*/src defines a free function named dot or cross over such arrays, unless
EXACT_EXCEPTIONS says why. It reads functions at any indentation that take no self.
An array type is read as written or through a type alias of the file or, where
the file has none of that name, of its crate. Number types that are structs, such as
Vector3, and other names of functions are not seen.

Every named distance of the editing engine and of the writer of its results is in
crates/catallax-edit/src/close.rs, with a doc comment that ends in its kind. The check
reads the constants of type f64 or an array of f64, in the engine and in the files of
the import crate that write and judge its results. A constant there that is no
distance is named in NOT_A_DISTANCE with the reason. It does not see a number written
straight into code, or a constant of another type.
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

EXACT_HOME = "crates/catallax-numbers/src/vector.rs"

# Files with their own dot or cross over exact or enclosing numbers, and why.
EXACT_EXCEPTIONS = {
    "crates/catallax-boolean/src/project.rs": "charged: rounds the exact vector to balls through the Decider",
    "crates/catallax-features/src/deform/jet.rs": "over jets, whose operations are their own",
    "crates/catallax-features/src/fillet_numerical_vertex.rs": "dot adds to a zero ball first, so the enclosure is built differently",
    "crates/catallax-field/src/fitted_motion.rs": "dot adds to an interval zero first, which can widen the enclosure",
    "crates/catallax-field/src/spline_spine.rs": "charged through the Decider",
    "crates/catallax-import/src/hull.rs": "charged, and fails with NotVerified",
    "crates/catallax-import/src/incidence_arithmetic.rs": "charged, and fails with a String",
    "crates/catallax-import/src/planar_arithmetic.rs": "charged: incidence_arithmetic with ImportRefusal",
    "crates/catallax-import/src/tolerant/repair.rs": "charged, and fails with the repair Error",
    "crates/catallax-import/src/tolerant/repair/checks.rs": "charged, and fails with the repair Error",
    "crates/catallax-intersect/src/hits/spline_patch/bilinear.rs": "charged through the Decider",
    "crates/catallax-intersect/src/pair/rational_patch/circular_section.rs": "charged by exact_mul and exact_add, which charge a zero or a one differently",
    "crates/catallax-shapes/src/rational_patch/pair/border.rs": "charged, and adds to zero first",
    "crates/catallax-shapes/src/rational_patch/pair/net.rs": "charged through the Decider",
    "crates/catallax-shapes/src/rational_sheet.rs": "cross leaves out products with a zero, which builds another Real",
    "crates/catallax-step/src/tests/certified_spline.rs": "test code keeps its own, to judge the writer apart from it",
}

TABLE = "crates/catallax-edit/src/close.rs"
DISTANCE_FILES = (
    "crates/catallax-edit/src/**/*.rs",
    "crates/catallax-import/src/tolerant/edit.rs",
    "crates/catallax-import/src/tolerant/edit/**/*.rs",
)

# Constants outside the table, and why each is no distance.
NOT_A_DISTANCE = {
    "crates/catallax-edit/src/chart.rs": {
        "SHARE": "the golden ratio's inverse, the step of a golden section search",
        "FAR": "an unbounded range, no limit",
    },
    "crates/catallax-edit/src/face/unroll.rs": {
        "H": "the step of a difference quotient",
    },
    "crates/catallax-edit/src/fitted.rs": {
        "ARC": "test data: the turn of one arc of a thread flank",
        "RISE": "test data: the rise of a thread flank",
    },
    "crates/catallax-edit/src/meet/apart.rs": {
        "WIDE": "test data: the size of a test face",
    },
    "crates/catallax-edit/src/meet/section.rs": {
        "TURN": "the full turn, an alias of TAU",
    },
    "crates/catallax-edit/src/round/corner.rs": {
        "EASE": "the weight of a smoothing term in a least squares fit",
    },
    "crates/catallax-edit/src/round/strip.rs": {
        "K": "a coefficient of an easing polynomial",
    },
    "crates/catallax-import/src/tolerant/edit/iges.rs": {
        "BY": "test data: how far a test surface is carried on",
    },
}

KINDS = (
    "Kind: a multiple of the floor.",
    "Kind: a length of the model.",
    "Kind: a share of a size.",
    "Kind: fixed from outside.",
)

NUMBER = re.compile(
    r"^\s*(?:pub(?:\([^)]*\))? )?const (\w+)\s*:\s*(?:f64|\[f64;[^\]]*\])\s*=", re.M
)
CONSTANT = re.compile(r"^(?:pub(?:\([^)]*\))? )?const (\w+)\s*:")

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


EXACT_NUMBERS = {"Rational", "Real", "Ball", "Interval"}
RENAMED = re.compile(r"\b(?:Rational|Real|Ball|Interval) as (\w+)")
EXACT_FUNCTION = re.compile(
    r"^[ \t]*(?:pub(?:\([^)]*\))? )?(?:const )?fn (dot|cross)\b[^(]*\(([^)]*)\)", re.M
)


def own_exact_functions():
    """Each file outside the home that defines dot or cross over exact arrays."""
    files = dict(sources())
    numbers = set(EXACT_NUMBERS)
    for text in files.values():
        numbers.update(RENAMED.findall(text))
        numbers.update(n for n, means in ALIAS.findall(text) if means in EXACT_NUMBERS)
    exact = re.compile(rf"\[\s*&?(?:{'|'.join(sorted(numbers))})\s*;")
    crates = {}
    for path, text in files.items():
        for name, means in ALIAS.findall(text):
            if exact.search(means):
                crates.setdefault(path.split("/")[1], set()).add(name)
    found = {}
    for path, text in files.items():
        if path == EXACT_HOME:
            continue
        aliases = ALIAS.findall(text)
        other = {name for name, means in aliases if not exact.search(means)}
        own = {name for name, means in aliases if exact.search(means)}
        names = (crates.get(path.split("/")[1], set()) | own) - (other - own)
        vector = exact.pattern
        if names:
            vector += rf"|:\s*&?(?:{'|'.join(sorted(names))})\b(?!<)"
        for name, parameters in EXACT_FUNCTION.findall(text):
            if "self" not in parameters.split(",")[0] and re.search(vector, parameters):
                found.setdefault(path, []).append(name)
    return found


def own_numbers():
    """Each file outside the table that names a number, with the names."""
    found = {}
    for pattern in DISTANCE_FILES:
        for path in sorted(ROOT.glob(pattern)):
            name = path.relative_to(ROOT).as_posix()
            if name != TABLE:
                found.update({name: names} if (names := NUMBER.findall(path.read_text())) else {})
    return found


def kindless():
    """Each constant of the table whose doc comment does not end in its kind."""
    found, doc = [], []
    for line in (ROOT / TABLE).read_text().splitlines():
        if line.startswith("///"):
            doc.append(line[3:].strip())
            continue
        if line.startswith("#["):
            continue
        constant = CONSTANT.match(line)
        if constant and (not doc or doc[-1] not in KINDS):
            found.append(constant.group(1))
        doc = []
    return found


class WrittenOnce(unittest.TestCase):
    def test_no_file_has_its_own_vector_helper(self):
        new = {path: names for path, names in own_functions().items() if path not in EXCEPTIONS}
        self.assertEqual(new, {}, f"take these from {HOME}")

    def test_every_exception_still_holds(self):
        stale = sorted(set(EXCEPTIONS) - set(own_functions()))
        self.assertEqual(stale, [], "these files no longer need their exception")


    def test_no_file_has_its_own_exact_dot_or_cross(self):
        new = {
            path: names
            for path, names in own_exact_functions().items()
            if path not in EXACT_EXCEPTIONS
        }
        self.assertEqual(new, {}, f"take these from {EXACT_HOME}")

    def test_every_exact_exception_still_holds(self):
        stale = sorted(set(EXACT_EXCEPTIONS) - set(own_exact_functions()))
        self.assertEqual(stale, [], "these files no longer need their exception")

    def test_every_distance_is_in_the_table(self):
        new = {
            path: rest
            for path, names in own_numbers().items()
            if (rest := [n for n in names if n not in NOT_A_DISTANCE.get(path, {})])
        }
        self.assertEqual(new, {}, f"put these in {TABLE}, or say why each is no distance")

    def test_every_number_that_is_no_distance_is_still_there(self):
        found = own_numbers()
        stale = [
            f"{path}: {name}"
            for path, names in NOT_A_DISTANCE.items()
            for name in names
            if name not in found.get(path, [])
        ]
        self.assertEqual(stale, [], "these entries name nothing")

    def test_every_distance_says_its_kind(self):
        self.assertEqual(kindless(), [], f"end the doc comment with one of {KINDS}")


if __name__ == "__main__":
    unittest.main()
