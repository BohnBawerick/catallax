"""Between the steps of a recipe a body is a catallax_topology::Model. The copy that an edit
works on lives no longer than the step that reads it from the Model: no type of the engine
outside tolerant/edit and catallax-edit has a field of one, and what is held between steps has none inside."""

import pathlib
import re
import unittest

CRATES = pathlib.Path(__file__).resolve().parents[2] / "crates"
EDIT = "catallax-import/src/tolerant/edit"
# The working solid's own crate.
ENGINE = "catallax-edit/src/"
# A struct or an enum with all of its fields, or a type alias with what it names.
TYPE = re.compile(
    r"\b(?:struct|enum|union)\s+\w+[^;{(=]*(?:\{(?:[^{}]|\{(?:[^{}]|\{[^{}]*\})*\})*\}|\([^;]*\))"
    r"|\btype\s+\w+[^;]*;"
)
COPY = re.compile(r"\bEditSolid\b|\bedit::Solid\b|\bsolid::Solid\b|\bcatallax_edit::Solid\b")
# The type that a recipe holds, and what none of its fields may be.
HELD = re.compile(r"\bpub struct StoredSolid \{(.*?)\n\}", re.S)
WORKED_ON = re.compile(r"\b(?:Solid|EditSolid)\b")


def code(text):
    return re.sub(r"//[^\n]*", "", text)


def holders(text):
    """The types of a file that have a field of an edit's copy."""
    return [found for found in TYPE.findall(code(text)) if COPY.search(found)]


class NoHeldCopy(unittest.TestCase):
    def test_no_type_outside_the_edits_holds_their_copy(self):
        found = []
        for path in sorted(CRATES.glob("*/src/**/*.rs")):
            place = path.relative_to(CRATES).as_posix()
            if not place.startswith((EDIT, ENGINE)):
                found += [f"{place}: {own.splitlines()[0]}" for own in holders(path.read_text())]
        self.assertEqual(found, [], "hold a catallax_import::tolerant::edit::StoredSolid")

    def test_what_is_held_between_steps_has_no_copy_inside(self):
        [fields] = HELD.findall(code((CRATES / f"{EDIT}.rs").read_text()))
        self.assertEqual(WORKED_ON.findall(fields), [], "a held body is a Model")

    def test_it_sees_a_held_copy(self):
        for planted in (
            "struct Step {\n    body: Arc<EditSolid>,\n}",
            "enum Kept {\n    Fresh(Arc<EditSolid>),\n}",
            "enum Kept {\n    Own { solid: EditSolid },\n}",
            "struct Body(edit::Solid);",
            "struct Body(catallax_edit::solid::Solid);",
            "struct Body {\n    solid: Arc<solid::Solid>,\n}",
            "type Bodies = BTreeMap<StepId, EditSolid>;",
        ):
            self.assertTrue(holders(planted), planted)
        self.assertFalse(holders("struct Held {\n    // Was an EditSolid.\n    body: StoredSolid,\n}"))


if __name__ == "__main__":
    unittest.main()
