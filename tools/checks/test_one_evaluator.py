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

# What the rules below also find and is no second evaluator, each with why it
# stays: a folder, or the functions of one file. A new function of a file fails.
STAYS = {
    # Ported from SMLib and gated against it, so it keeps SMLib's own steps.
    "catallax-trace/": ("tracing ported from SMLib", ""),
    "catallax-shapes/src/form/": ("a form's own cubic patches, with interval bounds", ""),
    "catallax-shapes/src/tessellation/": ("enclosed points of rational pieces", ""),
    "catallax-topology/src/numerical/surface/skin/": ("offset proofs on Bernstein forms", ""),
    # Bernstein algebra that bounds or solves, and places no point.
    "catallax-app/src/views/spline/bernstein.rs": ("silhouette equations", "bezier_row"),
    "catallax-field/src/patch_distance.rs": ("a distance bound with intervals", "casteljau"),
    "catallax-shapes/src/rational_patch/directions.rs": (
        "bounds of directions",
        "basis fails_at_a_point restrict steps",
    ),
    "catallax-shapes/src/spline_fillet/numerical_corner_patch.rs": (
        "the blend's own Bernstein basis",
        "admitted basis",
    ),
    "catallax-shapes/src/spline_fillet/numerical_corner_sections.rs": (
        "the blend's own Bernstein basis",
        "basis row",
    ),
    "catallax-step/src/numerical/rounding.rs": ("a bound of a speed", "spline_speed"),
    "catallax-features/src/boolean_tolerant/geometry.rs": ("a bound of slopes", "read"),
    "catallax-import/src/tolerant/edit/bound.rs": (
        "bounds of a distance",
        "beside_feet from_patch",
    ),
    # Building a spline, or reading its knots, which works out no point.
    "catallax-features/src/numerical_embedding.rs": (
        "slopes at the ends, and steps on enclosed points",
        "invert one_tangent_at_closure",
    ),
    "catallax-features/src/numerical_embedding/guides.rs": (
        "speeds at the ends of a fit",
        "endpoint_jets join",
    ),
    "catallax-features/src/offset_path.rs": ("exact spans of a path", "offset_path"),
    "catallax-features/src/deform/source.rs": ("exact jets of a deformed curve", "de_boor"),
    "catallax-import/src/tolerant/admission.rs": ("the ends of an edge's copy", "uv"),
    "catallax-import/src/tolerant/edit/geom.rs": (
        "boxes, a patch carried on past its border, and knots that start elsewhere",
        "carried cells rolled smooth_way",
    ),
    "catallax-mesh/src/float/numerical.rs": ("where an edge is looked at", "sample"),
    "catallax-preview/src/mesher/surface.rs": ("knots as the screen takes them", "pack_knots"),
    # One Bezier span inside a builder that rounds and proves its own result. A
    # changed last digit there is a changed answer, so these keep their own steps.
    "catallax-app/src/soliddraft.rs": ("reads a sketch's span", "bezier"),
    "catallax-app/src/views/fit.rs": ("the spans of a drawn curve's fit", "bezier bezier_point"),
    "catallax-features/src/general_sweep/guided_loft.rs": ("a guide's span", "bezier"),
    "catallax-features/src/tapered_fit.rs": ("the cells of a tapered wall", "bernstein"),
    "catallax-features/src/wrap.rs": ("least squares on one span", "bernstein"),
    "catallax-import/src/tolerant/edit/series.rs": ("powers of a series", "bernstein"),
    "catallax-shapes/src/curve_offset.rs": ("exact spans of an offset", "bernstein"),
    "catallax-shapes/src/spline_fillet/cut_curve.rs": ("where to cut, then proved", "bernstein"),
    # The middle of a rolling ball beside a rim or a saddle, which is no spline
    # and has no evaluator: the best of many places, closed in on.
    "catallax-field/src/rolling_region/rim.rs": ("a rolling ball's middle", "nearest"),
    "catallax-field/src/rolling_region/saddle.rs": ("a rolling ball's middle", "nearest"),
    "catallax-field/src/rolling_region/seam.rs": ("a rolling ball's middle", "nearest"),
    # Halves an edge to where its own foot crosses a knot line of a face.
    "catallax-import/src/tolerant/edit/level.rs": ("the knot lines an edge crosses", "stops"),
    # Steps from a known start on exact or enclosed points.
    "catallax-app/src/views/hidden/surface.rs": ("steps on exact points", "invert"),
    "catallax-features/src/fillet_native.rs": ("where two contacts meet", "junction"),
    "catallax-mesh/src/preview/imported.rs": ("steps on enclosed points", "project"),
    "catallax-shapes/src/spline_fillet/numerical.rs": ("steps on a rolling centre", "foot_gap"),
    # Steps from a known start on points of the one evaluator.
    "catallax-import/src/tolerant/admission/fit/crossing.rs": ("two edges", "intersection"),
    "catallax-import/src/tolerant/admission/step/uv/band.rs": ("a rim's start", "rim_foot"),
    "catallax-import/src/tolerant/admission/step/uv/fit.rs": ("between stations", "project"),
    "catallax-import/src/tolerant/edit/boolean.rs": ("where three surfaces meet", "meet"),
    "catallax-import/src/tolerant/edit/sheet.rs": ("where two strips meet", "meet"),
    "catallax-import/src/tolerant/edit/write.rs": ("an edge's copy", "trace"),
    # Beside a pole a step round it moves the point by next to nothing, and the
    # shared search keeps the angle it was given. These steps are measured by the
    # distance from the pole, so the angle is found too.
    "catallax-mesh/src/preview/turning.rs": ("steps beside a pole", "stepped"),
}

NAME = re.compile(
    r"\bfn\s+(casteljau|de_casteljau|de_boor|cox_de_boor|basis_functions|basis_values|"
    r"basis|bernstein|bezier|bezier_point|find_span|knot_span|bezier_piece|blossom|polar)\b"
)
FUNCTION = re.compile(r"(?m)^(?=\s*(?:pub(?:\([^)]*\))?\s+)?(?:const\s+)?fn\s)")
# A knot that is read. Two of them, a difference and a division are a share of
# a span, or a search for one.
KNOT = re.compile(r"\bknots?\w*(?:\[[^\[\]]+\])*\[(?!\.\.)[^\[\]]*\]")
SHARE = re.compile(r"[^/]/[^/=]")
# Two equations for two parameters, solved again and again from products of
# slopes: steps toward a nearest point.
PAIR = re.compile(r"\b(\w+)\s*\*\s*(\w+)\s*-\s*(\w+)\s*\*\s*\3\b")
AGAIN = re.compile(r"\bfor _ in|\bloop\b|\bwhile\b")
# A nearest place taken from so many places looked at.
LOOKED = re.compile(r"\bfn\s+\w*(?:nearest|foot|project)\w*\b")
MANY = re.compile(r"\bconst (?:SAMPLES|GRID|STARTS)\b")
PRODUCT = re.compile(r"\bdot\(&?\w+, &?\w+\)")


def functions(text):
    """The functions of a file without its tests, each with its text."""
    tests = text.find("#[cfg(test)]\nmod tests")
    code = text if tests < 0 else text[:tests]
    code = re.sub(r"//[^\n]*", "", code)
    return [part for part in FUNCTION.split(code) if FUNCTION.match(part)]


def works_out(body):
    """Whether a function works out a spline or a nearest point in binary64."""
    if not re.search(r"\bf64\b|\bUv\b", body):
        return False
    share = SHARE.search(body)
    knots = len(KNOT.findall(body)) >= 2 and share and " - " in body
    steps = PAIR.search(body) and share and AGAIN.search(body) and len(PRODUCT.findall(body)) >= 3
    looked = LOOKED.search(body) and MANY.search(body)
    return bool(NAME.search(body) or knots or steps or looked)


def evaluators(text):
    """The names of a file's functions that work a spline or a foot out."""
    name = re.compile(r"\bfn\s+(\w+)")
    return [name.search(body).group(1) for body in functions(text) if works_out(body)]


class OneEvaluator(unittest.TestCase):
    def test_what_was_replaced_stays_gone(self):
        back = [path for path in GONE if (CRATES / path).exists()]
        self.assertEqual(back, [], "use catallax_shapes::binary64 instead")

    def test_no_other_code_works_out_a_spline(self):
        folders = (HOME, *(place for place in STAYS if place.endswith("/")))
        found = []
        for path in sorted(CRATES.glob("*/src/**/*.rs")):
            place = path.relative_to(CRATES).as_posix()
            if place.startswith(folders) or place.endswith("/tests.rs"):
                continue
            own = STAYS.get(place, ("", ""))[1].split()
            names = evaluators(path.read_text())
            found += [f"{place}: {name}" for name in names if name not in own]
        self.assertEqual(found, [], "use catallax_shapes::binary64 instead")

    def test_the_list_of_what_stays_is_no_longer_than_it_has_to_be(self):
        for place, (_, names) in STAYS.items():
            with self.subTest(place):
                own = CRATES / place
                files = sorted(own.glob("**/*.rs")) if own.is_dir() else [own]
                found = {name for file in files for name in evaluators(file.read_text())}
                self.assertTrue(found)
                self.assertLessEqual(set(names.split()), found)

    def test_it_sees_an_evaluator(self):
        planted = """
fn share(knots: &[f64], i: usize, t: f64) -> f64 {
    (t - knots[i]) / (knots[i + 1] - knots[i])
}
fn casteljau(row: &mut [f64], s: f64) {}
fn count(knots: &[f64]) -> usize { knots.len() }
fn of(degree: usize, knots: &[f64], s: usize, t: f64) -> f64 {
    let (a, b) = (knots[s + 1 - degree], knots[s + 1]);
    let width = b - a;
    (t - a) / width
}
fn descend(p: V, start: Uv) -> Uv {
    for _ in 0..40 {
        let (a, b, c) = (dot(du, du), dot(du, dv), dot(dv, dv));
        let det = a * c - b * b;
        uv = [uv[0] + (e * c - g * b) / det, uv[1] + (g * a - e * b) / det];
    }
    uv
}
"""
        self.assertEqual(evaluators(planted), ["share", "casteljau", "of", "descend"])


if __name__ == "__main__":
    unittest.main()
