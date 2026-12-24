import contextlib
import hashlib
import io
import json
from pathlib import Path
import struct
import subprocess
import sys
import tempfile
import unittest

from check import compare, migrate, parse


class DifferentialComparison(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        root = Path(directory.name)
        self.main = root / "main.jsonl"
        self.candidate = root / "candidate.jsonl"
        self.key = ["catallax-features", "saddle_fillets", "case", "mesh_body_impl", "options", 1]
        self.old = {"key": self.key, "sha256": "a" * 64, "carriers": "saddle", "work": None}
        self.new = {**self.old, "sha256": "b" * 64, "work": [44, 0, 0, 0]}
        self.write(self.main, self.old)
        self.write(self.candidate, self.new)

    @staticmethod
    def write(path, row):
        path.write_text(json.dumps(row) + "\n")

    def compare_quietly(self):
        with contextlib.redirect_stdout(io.StringIO()):
            return compare(self.main, self.candidate)

    def test_worker_captures_must_match_exactly(self):
        self.assertTrue(self.compare_quietly())
        self.write(self.candidate, self.old)
        self.assertFalse(self.compare_quietly())

    def test_unmeasured_work_differs_from_measured_zero(self):
        self.write(self.candidate, {**self.old, "work": [0, 0, 0, 0]})
        self.assertTrue(self.compare_quietly())

    def test_requires_an_explicit_work_field(self):
        self.write(self.candidate, {key: value for key, value in self.old.items() if key != "work"})
        with self.assertRaisesRegex(ValueError, "missing work field"):
            self.compare_quietly()

    def test_refuses_to_compare_rows_from_different_collectors(self):
        self.write(self.candidate, {**self.old, "format": 1})
        with self.assertRaisesRegex(ValueError, "different collectors"):
            self.compare_quietly()

    def test_migration_maps_each_probe_result_to_one_interface_result(self):
        def rows(path, results, **fields):
            lines = []
            for count, (options, digest) in enumerate(results, 1):
                key = [*self.key[:4], options, count]
                lines.append(json.dumps({**self.old, "key": key, "sha256": digest, **fields}))
            path.write_text("\n".join(lines) + "\n")

        probe = [("Debug", "a" * 64), ("Debug", "b" * 64)]
        rows(self.main, probe)
        rows(self.candidate, [("explicit", "c" * 64), ("explicit", "d" * 64)], format=1)
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertFalse(migrate(self.main, self.candidate))
            # Two different probe results cannot become one interface result.
            rows(self.candidate, [("explicit", "c" * 64), ("explicit", "c" * 64)], format=1)
            self.assertTrue(migrate(self.main, self.candidate))


class DisplayGate(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        root = Path(directory.name)
        self.main, self.head = root / "main", root / "head"
        self.main.mkdir()
        self.head.mkdir()
        self.trade_offs = root / "trade-offs.json"
        self.base_trade_offs = root / "base-trade-offs.json"
        self.key = ["catallax-mesh", "native_boundaries", "triangle", "mesh_body_impl", "options", 1]
        self.old = self.mesh(1.0)
        self.write(self.main / "1.jsonl", self.old)
        self.candidate(self.old)

    def mesh(self, x):
        # Length-prefixed outcome, position count, then binary64 coordinates.
        encoded = struct.pack("<Q", 2) + b"ok" + struct.pack("<Q9d", 3, 0, 0, 0, x, 0, 0, 0, 1, 0)
        return {"key": self.key, "sha256": hashlib.sha256(encoded).hexdigest(),
                "carriers": "", "format": 2, "work": None, "refused": False}

    @staticmethod
    def write(path, row):
        path.write_text(json.dumps(row) + "\n")

    def candidate(self, row):
        for workers in (1, 4):
            self.write(self.head / f"{workers}.jsonl", row)

    def accept(self, path, cause):
        path.write_text(json.dumps({"format": "catallax-trade-offs/1", "entries": [{
            "cause": cause, "gained": "one sphere ring now draws", "gained_parts": 1,
            "lost": "this triangle is refused", "why": "the planted case",
            "lost_parts": ["display/catallax-mesh::native_boundaries::triangle::mesh_body_impl"]}]}))

    @staticmethod
    def cli(*args, stdin=None):
        return subprocess.run([sys.executable, "-B", str(Path(__file__).with_name("check.py")), *args],
                              text=True, input=stdin, capture_output=True, check=False)

    def gate(self, *flags):
        return self.cli("compare", self.main, self.head, "--gate", *flags)

    def test_a_moved_vertex_passes_and_is_listed(self):
        # The seed main capture predates outcome metadata; its digest is still comparable.
        legacy = {key: value for key, value in self.old.items() if key != "refused"}
        self.write(self.main / "1.jsonl", {**legacy, "format": 1})
        self.candidate(self.mesh(1.01))
        accepted = self.gate()
        self.assertEqual(accepted.returncode, 0, accepted.stdout + accepted.stderr)
        self.assertIn("| changed | different display result: mesh_body_impl | 1 |", accepted.stdout)

    def test_a_new_refusal_needs_an_entry_this_change_adds(self):
        self.candidate({**self.old, "sha256": "e" * 64, "refused": True})
        rejected = self.gate()
        self.assertEqual(rejected.returncode, 1, rejected.stderr)
        self.assertIn("unexplained worse: display now refused: mesh_body_impl", rejected.stdout)
        self.accept(self.trade_offs, "display now refused: mesh_body_impl")
        accepted = self.gate("--trade-offs", self.trade_offs)
        self.assertEqual(accepted.returncode, 0, accepted.stdout + accepted.stderr)
        # The same entry already on main explained an earlier loss, not this one.
        self.accept(self.base_trade_offs, "display now refused: mesh_body_impl")
        rejected = self.gate("--trade-offs", self.trade_offs, "--base-trade-offs", self.base_trade_offs)
        self.assertEqual(rejected.returncode, 1, rejected.stderr)

    def test_a_worker_difference_always_fails(self):
        self.write(self.head / "1.jsonl", self.mesh(1.01))
        rejected = self.gate()
        self.assertEqual(rejected.returncode, 1, rejected.stderr)
        self.assertIn("worker difference", rejected.stdout)

    def test_worker_matched_work_change_is_no_change(self):
        self.candidate({**self.old, "work": [30, 0, 2, 0]})
        accepted = self.gate()
        self.assertEqual(accepted.returncode, 0, accepted.stdout + accepted.stderr)

    def test_selector_skips_non_display_paths_but_detects_display_code_and_suites(self):
        docs = "ROADMAP.md\0crates/catallax-step/src/writer.rs\0"
        self.assertEqual(self.cli("affected", stdin=docs).stdout, "false\n")
        for display_path in ("crates/catallax-mesh/src/assembly.rs",
                             "crates/catallax-field/src/patch_shell/display.rs",
                             "crates/catallax-app/tests/generator_fillet_display.rs"):
            with self.subTest(path=display_path):
                self.assertEqual(self.cli("affected", stdin=docs + display_path + "\0").stdout, "true\n")

    def test_interface_records_distinguish_refusals_from_meshes_without_rehashing(self):
        fields = f"case\tmesh_body_impl\t\toptions\tnull\t{self.old['sha256']}"
        for version, status in ((1, ""), (2, "\tok"), (2, "\trefused")):
            row = parse(f"displaycapture\t{version}\t{fields}{status}\n", "interface")
            self.assertEqual(row["sha256"], self.old["sha256"])
            self.assertEqual(row.get("refused"), status == "\trefused" if version == 2 else None)
