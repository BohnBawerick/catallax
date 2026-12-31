"""One type holds a solid: the Model of catallax-topology.

This check fails when a type that the Model replaces is named in one more file,
or comes back to a file that no longer names it, and when a type outside
catallax-topology begins to hold a solid of its own.

one_solid_left.txt lists each file that still names a replaced type. The list
only gets shorter: `python3 tools/checks/test_one_solid.py --trim` takes out what
is gone. A name with no line left may not come back anywhere.

Nor may the calls that drew such a type or read its boundary: any body of the Model
is drawn by crates/catallax-mesh/src/preview/body.rs and read by
crates/catallax-mesh/src/skin.rs.
"""

import pathlib
import re
import sys
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
CRATES = ROOT / "crates"
HOME = "catallax-topology/"
LEFT = pathlib.Path(__file__).with_name("one_solid_left.txt")

# The types that the Model replaces.
REPLACED = (
    "NumericalBody",
    "NumericalDefinition",
    "SplineSurfaceBody",
    "TolerantBody",
    "TolerantImport",
)
NAMED = re.compile(rf"\b(?:{'|'.join(REPLACED)})\b")

# What drew an opened part or read its boundary from types of its own, and what drew an
# exact body by its own charts or by a grid.
CALLS = re.compile(
    r"\b(?:preview_tolerant_body|preview_step|StepPreview|TolerantSkin"
    r"|preview_mesh_body|preview_checked|shared_spline_preview"
    r"|skin_tolerant_body|skin_numerical_body|recognise_tolerant|recognise_numerical)\b"
)

# Solids beside the Model that are still to go, by file. A line leaves with its type.
GOING = {
    "catallax-features/src/boolean_tolerant/operand.rs": "Operand",
    "catallax-iges/src/tolerant.rs": "Body",
    "catallax-import/src/numerical/analytic/constructed.rs": "SewnSurfaceBody",
    "catallax-import/src/recognize.rs": "Solid",
    "catallax-import/src/tolerant.rs": "TolerantBody",
    "catallax-import/src/tolerant/admission.rs": "TolerantSolid",
    "catallax-import/src/tolerant/edit.rs": "EditSolid",
    "catallax-import/src/tolerant/edit/solid.rs": "Solid",
}

# What the rule below also finds and is no second solid, each with why it stays.
STAYS = {
    "catallax-app/src/certified.rs": ("a model with its names", "CertifiedApplicationBody"),
    "catallax-app/src/lib.rs": (
        "a model with its names and its picture",
        "ApplicationBody EvaluatedApplicationBody IncrementalApplicationBody "
        "RenderingApplicationBody SolidDraftBody",
    ),
    "catallax-app/src/numerical_sweeps.rs": ("a sweep with its model", "SweepBody"),
    "catallax-app/src/preview.rs": ("a model with its picture", "PreviewApplicationBody"),
    "catallax-app/src/queries.rs": ("a model with where its faces come from", "SectionSolid"),
    "catallax-app/src/scene.rs": ("a file made from a mesh", "MeshSolid"),
    "catallax-app/tests/assembly_views.rs": ("the sizes of a test's part", "Solid"),
    "catallax-boolean/src/contact.rs": ("the places of a model's faces", "Solid"),
    "catallax-features/examples/guard_probe.rs": ("an opened body and its file", "Body"),
    "catallax-features/src/certified.rs": ("what a proof is made for", "PreparedBody"),
    "catallax-features/src/cone_sweep.rs": ("the sizes a sweep is built from", "ConeSweep"),
    "catallax-features/src/deform.rs": ("a length for each face and edge", "DeformBounds"),
    "catallax-features/src/draft_arrangement.rs": ("planes cut into cells", "Polyhedron"),
    "catallax-features/src/import_edit.rs": ("the lumps of a file's solid", "ImportedSolid"),
    "catallax-features/src/model_body.rs": ("a model with its recipe and tolerance", "ModelBody"),
    "catallax-features/src/planar_shell.rs": ("what a distance is taken to", "FiniteDistance"),
    "catallax-field/src/fillet_rolling.rs": ("a round's axis and radius", "Solid"),
    "catallax-field/src/printing/lattice_isotopy/polygons.rs": ("a cell of a lattice", "Solid"),
    "catallax-field/tests/nearest_face.rs": ("a model and its mesh", "Brep"),
    "catallax-import/src/brep_array.rs": ("a file made from an array", "BrepSolid"),
    "catallax-import/src/build.rs": ("a body of a model with its file's faces", "BuiltBody"),
    "catallax-import/src/build/fit/relations.rs": ("the unknowns of a fit", "Body"),
    "catallax-import/src/direct.rs": ("a file's text with its edits", "DirectSolid"),
    "catallax-import/src/mesh/fit/mod.rs": ("a file made from a mesh", "FittedSolid"),
    "catallax-import/src/mesh/fit/solid.rs": ("regions of a mesh being fitted", "Solid"),
    "catallax-import/src/tolerant/opened/selected_step.rs": (
        "what was read of a body, in numbers",
        "SelectedStepBody",
    ),
    "catallax-measure/src/entity/nearest/depth/tests.rs": ("where a test looks", "Solid"),
    "catallax-measure/src/weigh.rs": ("borrowed forms of a model's faces", "Boundary"),
    "catallax-measure/tests/common/fixtures.rs": ("what a test builds a model from", "Blueprint"),
    "catallax-measure/tests/solid_gap.rs": ("how a test builds a model", "Solid"),
    "catallax-mesh/src/assembly.rs": ("triangles", "DraftMesh"),
    "catallax-mesh/src/lib.rs": ("triangles", "Mesh"),
    "catallax-mesh/src/skin.rs": ("points along a model's edges, for the hole finder", "Skin"),
    "catallax-numbers/src/ahead.rs": ("the body of a job", "Body"),
    "catallax-shapes/src/form/cage.rs": ("the points a form is drawn from", "FormCage"),
    "catallax-shapes/src/form/refine.rs": ("one halving of those", "Round"),
}

# A struct with its fields, or another type by its name alone.
TYPE = re.compile(r"\b(?:struct|enum|type)\s+(\w+)[^;{(=]*(?:\{(.*?)\n\s*\})?", re.S)
SOLID = re.compile(r"(?:Body|Solid|Brep)$")
MANY = r"\s*:\s*(?:[\w:]+::)?(?:Vec|\w*Map|Arc|Box|&)[^\n]*"
FACES = re.compile(rf"\bfaces{MANY}")
BOUNDS = re.compile(rf"\b(?:edges|vertices|curves|shells){MANY}")
# A map from a model's own faces or edges says something about them. It holds none.
KEYED = re.compile(r"\b(?:Face|Edge|Vertex|Curve|Shell)Id\b")


def holds(fields):
    """Whether fields are faces of their own with what bounds them."""
    rows = [[row for row in own.findall(fields) if not KEYED.search(row)] for own in (FACES, BOUNDS)]
    return all(rows)


def solids(text):
    """The names of a file's types that are called a solid, or that hold one."""
    code = re.sub(r"//[^\n]*", "", text)
    return {
        name for name, fields in TYPE.findall(code) if SOLID.search(name) or holds(fields)
    }


def sources():
    """Every Rust file of every crate, tests and examples too, with its place."""
    for path in sorted(CRATES.glob("*/**/*.rs")):
        place = path.relative_to(CRATES).as_posix()
        if "/target/" not in place:
            yield place, path.read_text()


def named():
    """The replaced types that each file names, as lines of the list."""
    return {f"{name} {place}" for place, text in sources() for name in NAMED.findall(text)}


def left():
    """The lines of the list, without its comments."""
    return [line for line in LEFT.read_text().splitlines() if not line.startswith("#")]


class OneSolid(unittest.TestCase):
    def test_a_replaced_type_is_named_in_no_other_file(self):
        self.assertEqual(sorted(named() - set(left())), [], "use catallax_topology::Model")

    def test_the_list_of_what_is_left_is_no_longer_than_it_has_to_be(self):
        lines = left()
        self.assertEqual(lines, sorted(set(lines)))
        self.assertEqual(sorted(set(lines) - named()), [], "run this file with --trim")

    def test_no_other_type_holds_a_solid(self):
        found, known = set(), set()
        for place, text in sources():
            if not place.startswith(HOME):
                found |= {f"{place}: {name}" for name in solids(text)}
        for place, names in [*GOING.items(), *((at, own[1]) for at, own in STAYS.items())]:
            known |= {f"{place}: {name}" for name in names.split()}
        self.assertEqual(sorted(found - known), [], "a solid is a catallax_topology::Model")
        self.assertEqual(sorted(known - found), [], "take these out of the lists above")

    def test_no_call_that_a_body_of_the_model_replaced_comes_back(self):
        found = [
            f"{place}: {name}"
            for place, text in sources()
            for name in CALLS.findall(re.sub(r"//[^\n]*", "", text))
        ]
        self.assertEqual(found, [], "the calls that take a body of the model do this")
        self.assertTrue(CALLS.search("let mesh = preview_step(bytes, &options, dec)?;"))
        self.assertFalse(CALLS.search("let mesh = preview_body(&model, body, &options, dec)?;"))

    def test_it_sees_a_solid(self):
        planted = """
pub struct ForeignBody(Vec<u8>);
pub(crate) struct Sewn<'a> {
    pub faces: Vec<Patch<'a>>,
    // Each with its two faces.
    edges: std::collections::BTreeMap<String, Seam>,
}
struct Counts {
    faces: usize,
    edges: usize,
}
struct Origins {
    faces: BTreeMap<FaceId, String>,
    edges: BTreeMap<EdgeId, String>,
}
enum BodyKind {
    Sheet,
}
"""
        self.assertEqual(solids(planted), {"ForeignBody", "Sewn"})
        self.assertEqual(NAMED.findall("fn f(b: &NumericalBody, n: NumericalBodyId)"), ["NumericalBody"])


if __name__ == "__main__":
    if sys.argv[1:] == ["--trim"]:
        still = named()
        lines = LEFT.read_text().splitlines()
        LEFT.write_text("".join(f"{line}\n" for line in lines if line.startswith("#") or line in still))
    else:
        unittest.main()
