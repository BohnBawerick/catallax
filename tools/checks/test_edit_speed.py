"""Exact operation outcomes and non-increasing accepted work in hosted pairs."""
import contextlib
import io
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile
import textwrap
import unittest
from unittest import mock

import edit_speed

def call(work):
    return {
        "operation": "boolean", "status": "answered", "error": None,
        "max_work": 20_000_000, "nested": False, "on_capture_thread": True,
        "work": {"used": work, "exhausted": False}, "wall_ms": 1.0,
        "operation_log": {"format": "catallax-operation-log/1", "operations": [{
            "id": "cut", "operation": "boolean", "status": "answered",
            "marks": [], "refusal": None, "local_tolerances": None,
            "work": {"before": 0, "after": work, "used": work},
            "decisions": {"filter": 20, "refined": 2}, "wall_ms": 1.0,
        }]},
    }


class WorkGateTests(unittest.TestCase):
    def compare(self, before, after):
        with contextlib.redirect_stdout(io.StringIO()):
            edit_speed.compare_calls(before, after, "paired case")

    def test_malformed_json_costs_fail_on_both_sides(self):
        for invalid in (-1, True, False, 1.5, 100.0, "100", None):
            for side in ("baseline", "candidate"):
                with self.subTest(value=invalid, side=side):
                    before, after = call(100), call(0)
                    (before if side == "baseline" else after)["work"]["used"] = invalid
                    with self.assertRaises(ValueError):
                        self.compare([before], [after])

    def test_zero_and_large_integer_costs_remain_valid(self):
        self.compare([call(0)], [call(0)])
        self.compare([call((1 << 63) + 1)], [call(0)])

    def test_reductions_pass_but_even_one_extra_unit_fails(self):
        before, after = call(100), call(99)
        after["operation_log"]["operations"][0]["decisions"] = {"filter": 3, "refined": 0}
        self.compare([before], [after])
        with self.assertRaisesRegex(AssertionError, "accepted call work rose"):
            self.compare([before], [call(101)])

    def test_unordered_duplicates_are_matched_without_hiding_a_rise(self):
        self.compare([call(10), call(20)], [call(19), call(9)])
        with self.assertRaisesRegex(AssertionError, "accepted call work rose"):
            self.compare([call(10), call(20)], [call(21), call(8)])

    def test_lower_work_cannot_hide_changed_outcomes(self):
        for field, value in (("marks", [{"code": "changed-certificate"}]),
                             ("refusal", {"code": "changed-refusal"}),
                             ("status", "refused"),
                             ("local_tolerances", {"distance": "1/100"})):
            with self.subTest(field=field):
                after = call(99)
                after["operation_log"]["operations"][0][field] = value
                with self.assertRaisesRegex(AssertionError, "operation answers, marks or refusals changed"):
                    self.compare([call(100)], [after])

    def test_allowance_and_exhaustion_remain_part_of_the_contract(self):
        for mutate in (lambda value: value.update(max_work=20_000_001),
                       lambda value: value["work"].update(exhausted=True)):
            after = call(99)
            mutate(after)
            with self.assertRaisesRegex(AssertionError, "operation answers, marks or refusals changed"):
                self.compare([call(100)], [after])

    def test_identical_outcomes_cannot_hide_a_missing_call(self):
        with self.assertRaisesRegex(AssertionError, "operation multiplicity changed"):
            self.compare([call(100), call(90)], [call(99)])

    def test_unmeasured_calls_cannot_be_confused_with_zero_work(self):
        before = call(100)
        before.update(work=None, max_work=None, operation_log=None)
        self.compare([before], [dict(before)])
        after = dict(before, work={"used": 0, "exhausted": False})
        with self.assertRaisesRegex(AssertionError, "operation answers, marks or refusals changed"):
            self.compare([before], [after])


class NativeWorkGateTests(unittest.TestCase):
    def test_zero_and_large_integer_counts_are_parsed_exactly(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "work.txt"
            for count in (0, (1 << 63) + 1):
                with self.subTest(count=count):
                    path.write_text(f"{count}\n")
                    self.assertEqual(edit_speed.read_native_work(path), count)

    def test_malformed_files_cannot_seed_or_pass_a_reference(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "work.txt"
            for reference_work in (None, 100):
                for text in ("-1\n", "true\n", "1.5\n"):
                    with self.subTest(text=text, reference_work=reference_work):
                        path.write_text(text)
                        with self.assertRaises(ValueError):
                            edit_speed.read_native_work(path, reference_work)

    def test_native_references_require_non_increasing_work_including_zero(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "work.txt"
            for count, reference_work in ((0, 0), (99, 100), (100, 100)):
                with self.subTest(count=count, reference_work=reference_work):
                    path.write_text(f"{count}\n")
                    self.assertEqual(edit_speed.read_native_work(path, reference_work), count)
            for count, reference_work in ((1, 0), (101, 100)):
                with self.subTest(count=count, reference_work=reference_work):
                    path.write_text(f"{count}\n")
                    with self.assertRaises(AssertionError):
                        edit_speed.read_native_work(path, reference_work)


class RepeatedAnswerTests(unittest.TestCase):
    def test_a_revision_repeats_every_byte_for_no_more_work(self):
        with tempfile.TemporaryDirectory() as directory:
            first, again = (Path(directory) / name for name in ("first", "again"))
            for path in (first, again):
                path.mkdir()
                for name in edit_speed.FILES:
                    (path / name).write_bytes(b"exact " + name.encode())
                (path / "work.txt").write_text("10\n")
            self.assertEqual(edit_speed.repeats(first, again, edit_speed.FILES), 10)
            (again / "work.txt").write_text("11\n")
            with self.assertRaisesRegex(AssertionError, "accepted work rose"):
                edit_speed.repeats(first, again, edit_speed.FILES)
            for name in edit_speed.FILES:
                with self.subTest(name=name):
                    (again / name).write_bytes(b"changed")
                    with self.assertRaisesRegex(AssertionError, "exact answer changed"):
                        edit_speed.repeats(first, again, edit_speed.FILES)
                    (again / name).write_bytes(b"exact " + name.encode())


class GradedEditTests(unittest.TestCase):
    """Two kernels under one released application."""

    CLAIMS = {"status": "answered", "step": {"max_deviation": "1/1000000000", "faces": 6},
              "marks": [], "names": {"faces": [{"origins": ["top"]}, {"origins": ["side"]}]},
              "operations": [{"id": "cut", "operation": "boolean", "status": "answered", "marks": []}]}
    COMMAND = {"is_error": False, "output": "", "rebuild": {}, "references": [
        {"feature": "Sketch3", "slot": "sketch plane", "resolved": True, "repair": None}],
        "summary": {"body": {"faces": 6, "bounding_box": {"min": [0, 0, 0], "max": [1, 2, 3]}}}}

    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)

    def expect(self, rows, name, *causes):
        found = {(row["grade"], row["cause"]) for row in rows if row["grade"] != "same"}
        self.assertEqual(found, {(name, cause) for cause in causes})
        self.assertEqual(bool(edit_speed.grade.judge(rows, [])), name in ("worse", "disputed", "wrong"))

    def native(self, work=10, **claims):
        sides = []
        for name, stated, used in (("base", {}, 10), ("head", claims, work)):
            folder = self.root / name
            folder.mkdir(exist_ok=True)
            (folder / "claims.json").write_text(json.dumps({**self.CLAIMS, **stated}))
            (folder / "work.txt").write_text(f"{used}\n")
            sides.append(folder)
        return edit_speed.grade_native("edit/x/1", *sides, None)

    def test_a_recipe_answer_is_graded_by_what_it_states(self):
        self.expect(self.native(), "same")
        self.expect(self.native(work=11), "worse", "more accepted work")
        self.expect(self.native(marks=[{"code": "fit", "bound": "1"}]), "worse", "new mark fit")
        self.expect(self.native(step={"max_deviation": "1/1000000", "faces": 6}), "worse",
                    "larger step.max_deviation")
        self.expect(self.native(names={"faces": [{"origins": ["top"]}]}), "worse",
                    "no longer states names.faces[]")

    def application(self, *, calls=None, command=None, drop=None):
        sides = []
        for name, stated, logged in (("base", self.COMMAND, self.calls((10, 1000))),
                                     ("head", command or self.COMMAND, calls or self.calls((10, 1000)))):
            step = self.root / name / "bracket/commands/0001"
            step.mkdir(parents=True, exist_ok=True)
            for file, value in (("command.json", stated), ("kernel.json", {"calls": logged})):
                (step / file).write_text(json.dumps(value))
            (step / "viewport.png").write_bytes(b"picture")
            sides.append(self.root / name / "bracket")
        if drop:
            (sides[1] / "commands/0001" / drop).unlink()
        comparator = mock.Mock()
        comparator.problems.return_value = ["0001/viewport.png"] if command is None else ["0001/command.json"]
        comparator.text.side_effect = lambda path, *_: path.read_text().replace(
            '"rebuild": {}', '"rebuild": {"background_meshes_rebuilt": 1}').encode()
        return edit_speed.grade_application(comparator, *sides, (), None)

    @staticmethod
    def calls(work, status=("answered", "answered")):
        return [{**call(used), "question": question, "status": word}
                for question, used, word in zip("ab", work, status)]

    def test_each_call_is_graded_by_itself_not_by_the_sum(self):
        # One call gets much cheaper and another 900 times dearer.
        rows = self.application(calls=self.calls((1, 900_000)))
        self.assertIn(("worse", "more accepted work in boolean"), [(row["grade"], row["cause"]) for row in rows])
        # One call starts to answer and another stops.
        before = self.calls((10, 1000), ("answered", "refused"))
        after = self.calls((10, 1000), ("refused", "answered"))
        rows = edit_speed.grade.grade_answers([("x", ({"calls": before}, {}), ({"calls": after}, {}), False)], None)
        self.assertEqual({row["grade"] for row in rows}, {"better", "worse"})
        self.assertTrue(edit_speed.grade.judge(rows, []))

    def test_the_application_s_own_losses_need_an_entry(self):
        self.expect(self.application(), "changed", "another picture in viewport.png")
        self.expect(self.application(drop="viewport.png"), "worse", "no longer writes viewport.png")
        self.expect(self.application(command={**self.COMMAND, "is_error": True}), "worse", "is_error now true")
        lost = {**self.COMMAND, "references": [{**self.COMMAND["references"][0], "resolved": False}]}
        self.expect(self.application(command=lost), "worse", "no longer references[].resolved")
        moved = {**self.COMMAND, "summary": {"body": {"faces": 6, "bounding_box": {
            "min": [9, 0, 0], "max": [10, 2, 3]}}}}
        self.expect(self.application(command=moved), "disputed",
                    "summary.body.bounding_box.min[] contradicts the old answer",
                    "summary.body.bounding_box.max[] contradicts the old answer")


class LiveViewportTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        root = Path(temporary.name)
        self.base = root / "baseline/bracket"
        self.head = root / "candidate/bracket"
        self.probes = {path: root / "edit_display" for path in (self.base, self.head)}
        for path in (self.base, self.head):
            self.capture(path, 2, (0, 120))
            self.capture(path, 26, (0, 120))
            self.capture(path, 27, (-10, 130))

    def capture(self, root, step, extent, *, image=b"pinned renderer", chord=0.01, points=(), preview=None):
        path = root / "commands" / f"{step:04}"
        path.mkdir(parents=True, exist_ok=True)
        positions = [[x, 0, 0] for x in extent] + list(points)
        mesh = {"positions": positions, "indices": list(range(len(positions)))}
        (path / "viewport.png").write_bytes(image)
        (path / "viewport.mesh.json").write_text(json.dumps({
            "params": {"chord_height": chord}, "meshes": [mesh], "provisional": preview}))

    def compare(self):
        return edit_speed.compare_display(self.base, self.head, self.probes, (27,))

    def test_stale_post_edit_scene_fails_even_if_capture_is_repeatable(self):
        self.capture(self.head, 27, (0, 120), image=b"looks changed")
        with mock.patch("edit_speed.subprocess.run", return_value=mock.Mock(stdout="")):
            with self.assertRaisesRegex(AssertionError, "wrong live edit observation"):
                self.compare()

    def test_fixed_scene_renderer_and_chord_settings_stay_exact(self):
        self.capture(self.head, 2, (0, 120), image=b"changed renderer output")
        with self.assertRaisesRegex(AssertionError, "renderer changed for identical scene"):
            self.compare()
        self.capture(self.head, 2, (0, 120))
        self.capture(self.head, 27, (-10, 130), chord=0.02)
        with self.assertRaisesRegex(AssertionError, "viewport controls changed"):
            self.compare()

    def test_missing_live_capture_never_qualifies(self):
        (self.head / "commands/0027/viewport.mesh.json").unlink()
        with self.assertRaisesRegex(AssertionError, "missing live mesh or image"):
            self.compare()

    def test_mesh_change_requires_native_proof_and_only_allows_its_image(self):
        self.capture(self.head, 27, (-10, 130), image=b"new preview", points=([0, 1, 0],))
        with mock.patch("edit_speed.subprocess.run", side_effect=subprocess.CalledProcessError(1, [])):
            with self.assertRaises(subprocess.CalledProcessError):
                self.compare()
        with mock.patch("edit_speed.subprocess.run", return_value=mock.Mock(stdout="")):
            changed, rows = self.compare()
        self.assertEqual(changed, {"0027"})
        self.assertEqual([(row["part"], row["grade"]) for row in rows], [("edit/bracket/0027", "changed")])

    def test_a_better_preview_or_a_moved_control_scene_is_graded_not_refused(self):
        self.capture(self.base, 26, (0, 120), preview={"positions": [1]})
        self.capture(self.head, 26, (0, 120), preview={"positions": [2]})
        self.capture(self.head, 2, (0, 120), image=b"finer", points=([0, 1, 0],))
        with mock.patch("edit_speed.subprocess.run", return_value=mock.Mock(stdout="")) as probe:
            changed, rows = self.compare()
        self.assertEqual({row["cause"] for row in rows},
                         {"another preview mesh", "another live mesh, proved against its recipe"})
        self.assertEqual(changed, {"0002"})
        # The moved scene is proved like an edited one.
        self.assertTrue(any(str(argument).endswith("0002") for argument in probe.call_args.args[0]))
        self.capture(self.head, 26, (0, 120))
        with mock.patch("edit_speed.subprocess.run", return_value=mock.Mock(stdout="")):
            _, rows = self.compare()
        self.assertTrue(edit_speed.grade.judge(rows, []))

    def test_drawing_checks_the_local_plate_top_not_the_world_extent(self):
        base, head = (p.with_name("drawing") for p in (self.base, self.head))

        def capture(root, number, height, *, reverse=False):
            path = root / "commands" / f"{number:04}"
            path.mkdir(parents=True, exist_ok=True)
            # The tall triangle misses the probe, and its height never changes.
            mesh = {"positions": [[30, 10, height], [65, 10, height], [30, 40, height],
                                  [3, 10, 60], [6, 10, 60], [3, 40, 60]],
                    "indices": ([2, 1, 0] if reverse else [0, 1, 2]) + [3, 4, 5]}
            (path / "viewport.png").write_bytes(b"fresh" if reverse else b"reference")
            (path / "viewport.mesh.json").write_text(json.dumps({
                "params": {"chord_height": 0.01}, "meshes": [mesh], "provisional": None}))

        for root in (base, head):
            capture(root, 2, 10)
            capture(root, 23, 10)
            capture(root, 24, 12)
        probes = {path: self.probes[self.base] for path in (base, head)}
        capture(head, 24, 10, reverse=True)
        with mock.patch("edit_speed.subprocess.run", return_value=mock.Mock(stdout="")):
            with self.assertRaisesRegex(AssertionError, "wrong live edit observation"):
                edit_speed.compare_display(base, head, probes, (24,))
            capture(head, 24, 12, reverse=True)
            self.assertEqual(edit_speed.compare_display(base, head, probes, (24,))[0], {"0024"})


class ApplicationComparisonTests(unittest.TestCase):
    def test_exact_comparison_accepts_different_bundle_directory_names(self):
        with tempfile.TemporaryDirectory() as directory, contextlib.redirect_stdout(io.StringIO()):
            before, after = (Path(directory) / name for name in ("before", "after"))
            comparator = mock.Mock()
            comparator.problems.return_value = []
            edit_speed.compare_application(comparator, before, after, ())

            comparator.problems.return_value = ["protocol.json"]
            with self.assertRaisesRegex(AssertionError, "protocol.json"):
                edit_speed.compare_application(comparator, before, after, ())


class PerfLookupTests(unittest.TestCase):
    def test_kernel_tools_win_over_the_path_wrapper(self):
        with tempfile.TemporaryDirectory() as root:
            tools = Path(root)
            (tools / "6.8.0-1-azure").mkdir()
            (tools / "6.8.0-1-azure" / "perf").write_bytes(b"")
            self.assertEqual(edit_speed.find_perf(tools, lambda name: "/usr/bin/perf"),
                             tools / "6.8.0-1-azure" / "perf")

    def test_path_perf_when_kernel_tools_hold_none(self):
        # Ubuntu 26.04: linux-tools-* still create the directory, without perf.
        with tempfile.TemporaryDirectory() as root:
            (Path(root) / "7.0.0-43-generic").mkdir()
            self.assertEqual(edit_speed.find_perf(Path(root), lambda name: "/usr/bin/perf"),
                             Path("/usr/bin/perf"))

    def test_missing_perf_names_both_packages(self):
        with tempfile.TemporaryDirectory() as root, \
                self.assertRaisesRegex(SystemExit, "linux-perf"):
            edit_speed.find_perf(Path(root), lambda name: None)


class ApplicationCachePathTests(unittest.TestCase):
    def test_workflow_mapping_reaches_the_build_target_before_and_after_build(self):
        workflow = (Path(__file__).resolve().parents[2] /
                    ".github/workflows/rounded-step-speed.yml").read_text()
        mapping = re.search(
            r"app -> \$\{\{ steps\.([\w-]+)\.outputs\.([\w-]+) \}\}", workflow)
        self.assertIsNotNone(mapping, "application cache must consume a computed relative target")
        step_id, output_name = mapping.groups()
        step = re.search(
            rf"        id: {re.escape(step_id)}\n        run: \|\n((?:          [^\n]*\n)+)",
            workflow)
        self.assertIsNotNone(step)
        script = textwrap.dedent(step[1])
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            for layout in ("work/project", "workspace with spaces/deeper/project"):
                with self.subTest(layout=layout):
                    workspace = root / layout
                    (workspace / "app").mkdir(parents=True)
                    runner_temp = root / "runner temp"
                    target = runner_temp / "edit-build"
                    for exists in (False, True):
                        with self.subTest(target_exists=exists):
                            if exists:
                                target.mkdir(parents=True)
                            output = root / "outputs"
                            output.write_text("")
                            subprocess.run(["bash", "-eu", "-c", script], check=True,
                                           env={**os.environ, "GITHUB_WORKSPACE": str(workspace),
                                                "RUNNER_TEMP": str(runner_temp),
                                                "GITHUB_OUTPUT": str(output)})
                            values = dict(line.split("=", 1) for line in output.read_text().splitlines())
                            relative = Path(values[output_name])
                            self.assertFalse(relative.is_absolute())
                            self.assertEqual((workspace / "app" / relative).resolve(), target)
                    target.rmdir()

    def test_workflow_executes_driver_and_probes_from_merge_revision_not_candidate_head(self):
        workflow = (Path(__file__).resolve().parents[2] /
                    ".github/workflows/rounded-step-speed.yml").read_text()
        self.assertNotIn("candidate.tools.checks", workflow)
        self.assertNotIn("candidate/tools/checks", workflow)
        self.assertNotIn("candidate/ci/", workflow)
        self.assertNotIn("cp candidate/crates/catallax-cli/examples/", workflow)
        self.assertIn("from workflow.tools.checks.edit_speed import", workflow)
        self.assertIn("workflow/tools/checks/edit_speed.py", workflow)
        self.assertIn("cp workflow/crates/catallax-cli/examples/rounded_step.rs candidate/crates/catallax-cli/examples/rounded_step.rs", workflow)
        self.assertIn("cp workflow/crates/catallax-cli/examples/edit_answer.rs candidate/crates/catallax-cli/examples/edit_answer.rs", workflow)



class CpuCaptureTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.binary = self.root / "edit_answer"
        self.binary.write_bytes(b"native probe")
        self.source = self.root / "source/native.json"
        self.source.parent.mkdir()
        self.source.write_text("{}")
        for name in (*edit_speed.FILES, "stats.txt", "work.txt"):
            (self.source.parent / name).write_bytes(b"exact " + name.encode())
        self.dest = self.root / "captures"
        self.recordings = 0
        self.resolves = lambda index: True
        self.corrupt = False
        self.fail_record = False

    def run_probe(self, command, stdout, stderr, **kwargs):
        if command[1] == "record":
            self.recordings += 1
            if self.fail_record:
                raise subprocess.CalledProcessError(9, command)
            answer = Path(command[-1])
            answer.mkdir()
            for name in (*edit_speed.FILES, "stats.txt", "work.txt"):
                (answer / name).write_bytes((self.source.parent / name).read_bytes())
            if self.corrupt:
                (answer / "work.txt").write_bytes(b"changed work")
            Path(command[command.index("-o") + 1]).write_bytes(b"raw CPU capture")
        else:
            self.assertEqual(command[1], "script")
            stdout.write("catallax_boolean::graph::section\n" if self.resolves(self.recordings - 1)
                         else "unresolved native frame\n")

    def capture(self):
        with mock.patch.object(edit_speed, "find_perf", return_value=Path("/perf")), \
                mock.patch.object(edit_speed.subprocess, "check_output", return_value="perf test"), \
                mock.patch.object(edit_speed.subprocess, "run", side_effect=self.run_probe), \
                contextlib.redirect_stdout(io.StringIO()):
            edit_speed.capture_cpu_profile(self.binary, self.source, self.dest)

    def test_five_resolved_captures_are_still_required(self):
        self.capture()
        metadata = json.loads((self.dest / "metadata.json").read_text())
        self.assertEqual(self.recordings, 5)
        self.assertEqual(len(metadata["captures"]), 5)
        self.assertEqual(metadata["discarded_captures"], [])
        for index in range(5):
            self.assertIn("catallax_boolean", (self.dest / str(index) / "stacks.txt").read_text())

    def test_a_missed_phase_is_recaptured_and_its_raw_evidence_is_retained(self):
        self.resolves = lambda index: index != 0
        self.capture()
        metadata = json.loads((self.dest / "metadata.json").read_text())
        self.assertEqual(self.recordings, 6)
        self.assertEqual(len(metadata["captures"]), 5)
        self.assertEqual(metadata["captures"][0], dict(capture=0, attempts=2))
        self.assertEqual(metadata["discarded_captures"], ["unresolved/0-0"])
        discarded = self.dest / "unresolved/0-0"
        self.assertTrue((discarded / "perf.data").is_file())
        self.assertNotIn("catallax_boolean", (discarded / "stacks.txt").read_text())
        edit_speed.check_profile_answer(self.source, discarded)

    def test_missing_frames_after_the_bounded_attempts_still_fail(self):
        self.resolves = lambda index: index < 4
        with self.assertRaisesRegex(AssertionError, "after 5 attempts for capture 4"):
            self.capture()
        metadata = json.loads((self.dest / "metadata.json").read_text())
        self.assertEqual(self.recordings, 9)
        self.assertEqual(len(metadata["captures"]), 4)
        self.assertEqual(len(metadata["discarded_captures"]), 5)

    def test_a_missed_phase_cannot_hide_changed_answers_or_work(self):
        self.resolves = lambda index: False
        self.corrupt = True
        with self.assertRaisesRegex(AssertionError, "profiling changed an exact answer"):
            self.capture()
        self.assertEqual(self.recordings, 1)

    def test_perf_errors_are_not_retried_as_sampling_misses(self):
        self.fail_record = True
        with self.assertRaises(subprocess.CalledProcessError):
            self.capture()
        self.assertEqual(self.recordings, 1)

if __name__ == "__main__":
    unittest.main()
