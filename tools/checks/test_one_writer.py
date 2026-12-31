"""One way to write a solid within a tolerance to STEP, and one to IGES.

catallax_step::write_measured_step writes the STEP file, and catallax_import reads it
again. catallax_iges::write_iges writes the IGES file of every solid. This
check fails when a writer that they replaced comes back, or when other code writes the
record of such a file for itself.
"""

import pathlib
import re
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
CRATES = ROOT / "crates"
WRITER = "catallax-step/src/measured.rs"

GONE = [
    "catallax-iges/src/tolerant.rs",
    "catallax-step/src/numerical.rs",
    "catallax-step/src/numerical",
    "catallax-import/src/tolerant/admission/evidence.rs",
    "catallax-import/src/tolerant/admission/index.rs",
    "catallax-import/src/tolerant/admission/step.rs",
    "catallax-import/src/tolerant/admission/step",
]

# Names of the writers that were replaced, and of what only they offered.
NAMES = re.compile(
    r"\b(catallax_iges::tolerant|catallax_step::numerical|NumericalStepOptions|NumericalStepReport|NumericalSplineRounding|"
    r"build_for_selection|check_written|audit_written|LengthScale|Receiver(?:Profile|Report|Feature)|"
    r"NativeStepFile|ExportEvidence|export_body|standalone_body|StepGraphKind|source_unit_factors)\b"
)
# The first words of the record, as a file says them.
RECORD = re.compile(r"\"catallax (numerical approximate|recorded tolerance|moved corners)")


def code(path):
    """A file without its comments and its tests."""
    text = path.read_text().split("#[cfg(test)]\nmod tests {")[0]
    return re.sub(r"//[^\n]*", "", text)


def sources():
    for path in sorted(CRATES.glob("*/src/**/*.rs")):
        yield path.relative_to(CRATES).as_posix(), code(path)


class OneWriter(unittest.TestCase):
    def test_what_was_replaced_stays_gone(self):
        self.assertEqual([name for name in GONE if (CRATES / name).exists()], [])
        found = [
            f"{path.relative_to(CRATES)}: {match.group()}"
            for path in sorted(CRATES.glob("*/**/*.rs"))
            for match in NAMES.finditer(code(path))
        ]
        self.assertEqual(found, [], "catallax_step::write_measured_step writes a body as STEP, catallax_iges::write_iges as IGES")

    def test_only_the_writer_writes_the_record(self):
        found = [place for place, text in sources() if RECORD.search(text)]
        self.assertEqual(found, [WRITER])

    def test_it_sees_a_name_that_comes_back(self):
        self.assertTrue(NAMES.search("use catallax_step::numerical::{self, NumericalStepOptions};"))
        self.assertTrue(NAMES.search("catallax_iges::tolerant::write(&bodies, tolerance, out)"))
        self.assertTrue(NAMES.search("artifact.check_written(&bytes, dec)?;"))
        self.assertTrue(NAMES.search("import.export_body(body, &mut dec)"))
        self.assertFalse(NAMES.search("let written = write_fitted(&body, None, dec)?;"))
        self.assertTrue(RECORD.search('"catallax numerical approximate;source=part"'))


if __name__ == "__main__":
    unittest.main()
