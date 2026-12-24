"""Public release evidence rejects stale replays and unapproved changes."""
import copy
import os
import shutil
import subprocess
import sys
from types import SimpleNamespace
import unittest

from pathlib import Path
import tempfile
from unittest.mock import patch

import release
from release import check_summary, COMPARISONS, LABELS


class ReplayPolicyTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.trade_offs = Path(temporary.name) / "trade-offs.json"
        self.save([])
        patched = patch.object(release, "TRADE_OFFS", self.trade_offs)
        patched.start()
        self.addCleanup(patched.stop)

    def save(self, entries):
        release.write_json(self.trade_offs, {"format": "catallax-trade-offs/1",
                                             "release_baseline": "a" * 40, "entries": entries})

    def summary(self):
        run = {"cases": 477, "manifest_cases": 477, "crashes": 0, "cache_hits": 0,
               "outcomes": {"answered": 396, "numbers.operation-budget": 81},
               "work_total": 1000, "elapsed_ms": 2000, "binary_sha256": "b" * 64}
        summary = {"format": "catallax-release-replay/4", "base_sha": "a" * 40,
                   "candidate_sha": "b" * 40, "trade_offs_sha256": release.sha256(release.TRADE_OFFS),
                   "runs": {name: copy.deepcopy(run) for name in LABELS},
                   "comparisons": {name: {"cases": 477, "equal": True, "failures": []} for name in COMPARISONS}}
        summary["comparisons"][COMPARISONS[0]]["grades"] = []
        return summary

    def test_outcome_totals_must_cover_all_manifest_cases(self):
        summary = self.summary()
        summary["runs"]["candidate-w1"]["outcomes"]["answered"] -= 1
        with self.assertRaisesRegex(ValueError, "incomplete replay outcomes"):
            check_summary(summary, "b" * 40)

    def test_stale_commit_cannot_release(self):
        with self.assertRaisesRegex(ValueError, "selected commit"):
            check_summary(self.summary(), "c" * 40)

    def test_historical_dry_run_retains_source_and_still_requires_equality(self):
        summary = self.summary()
        result = check_summary(summary, "c" * 40, allow_historical=True)
        self.assertEqual(result["candidate_sha"], "b" * 40)
        summary["comparisons"][COMPARISONS[0]]["equal"] = False
        with self.assertRaisesRegex(ValueError, "comparison differs"):
            check_summary(summary, "c" * 40, allow_historical=True)

    def test_reject_incomplete_cached_and_crashed_runs(self):
        for field, value in (("cases", 476), ("manifest_cases", 476), ("cache_hits", 1), ("crashes", 1)):
            with self.subTest(field=field):
                summary = self.summary()
                summary["runs"]["candidate-w4"][field] = value
                with self.assertRaises(ValueError):
                    check_summary(summary, "b" * 40)

    def test_differing_or_missing_comparison_blocks_release(self):
        for change in ("unequal", "failure", "missing"):
            with self.subTest(change=change):
                summary = self.summary()
                if change == "unequal":
                    summary["comparisons"][COMPARISONS[0]]["equal"] = False
                elif change == "failure":
                    summary["comparisons"][COMPARISONS[0]]["failures"] = [{"cause": "step-bytes"}]
                else:
                    del summary["comparisons"][COMPARISONS[2]]
                with self.assertRaises(ValueError):
                    check_summary(summary, "b" * 40)

    def test_candidate_worker_builds_must_match(self):
        summary = self.summary()
        summary["runs"]["candidate-w2"]["binary_sha256"] = "c" * 64
        with self.assertRaisesRegex(ValueError, "different candidate binaries"):
            check_summary(summary, "b" * 40)

    def test_extra_metadata_is_not_a_public_summary(self):
        summary = self.summary()
        summary["input_paths"] = ["not-public"]
        with self.assertRaisesRegex(ValueError, "unexpected replay fields"):
            check_summary(summary, "b" * 40)

    def test_a_worse_case_needs_an_entry_and_a_wrong_one_cannot_have_one(self):
        summary = self.summary()
        worse = {"part": "replay/3", "grade": "worse", "cause": "now refused (boolean.tolerant-contact)"}
        summary["comparisons"][COMPARISONS[0]].update(equal=False, grades=[worse])
        with self.assertRaisesRegex(ValueError, "unexplained worse"):
            check_summary(summary, "b" * 40)
        entry = {"cause": worse["cause"], "gained": "leaning holes open", "gained_parts": 4,
                 "lost": "one touching hole", "lost_parts": ["replay/3"], "why": "no rule for contact yet"}
        self.save([entry])
        with self.assertRaisesRegex(ValueError, "trade-off file differs"):
            check_summary(summary, "b" * 40)
        summary["trade_offs_sha256"] = release.sha256(release.TRADE_OFFS)
        check_summary(summary, "b" * 40)
        worse["grade"] = "wrong"
        with self.assertRaisesRegex(ValueError, "wrong: replay/3"):
            check_summary(summary, "b" * 40)

    def test_selected_baseline_cannot_change(self):
        summary = self.summary()
        summary["base_sha"] = "c" * 40
        with self.assertRaisesRegex(ValueError, "baseline differs"):
            check_summary(summary, "b" * 40)

    def test_an_uncommitted_trade_off_file_cannot_generate_a_release_aggregate(self):
        with patch.object(release, "committed_bytes", return_value=b"other"), \
                patch.object(release, "load_driver"):
            with self.assertRaisesRegex(ValueError, "must be committed"):
                release.replay_summary(SimpleNamespace(runs=[], out="unused"))


class ReleaseSourceTests(unittest.TestCase):
    def test_publication_requires_matching_release_branch_ancestry(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "Cargo.toml").write_text('[workspace.package]\nversion = "0.1.1"\n')
            (root / "docs/archive/milestones").mkdir(parents=True)
            (root / "docs/archive/milestones/M1.md").write_text("# M1\n")

            def git(*args):
                subprocess.run(["git", *args], cwd=root, check=True,
                               stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)

            git("init")
            git("add", ".")
            git("-c", "user.name=Release test", "-c", "user.email=release@example.invalid",
                "commit", "-m", "candidate")
            git("update-ref", "refs/remotes/origin/main", "HEAD")
            git("update-ref", "refs/remotes/origin/release/0.2.0", "HEAD")
            args = SimpleNamespace(publish=True, tag="v0.1.1")
            with patch.object(release, "ROOT", root), patch.dict(
                    os.environ, GITHUB_OUTPUT=str(root / "outputs")):
                with self.assertRaises(subprocess.CalledProcessError):
                    release.prepare(args)
                git("update-ref", "refs/remotes/origin/release/0.1.1", "HEAD")
                release.prepare(args)
                (root / "Cargo.toml").write_text('[workspace.package]\nversion = "0.1.1"\n# release-only metadata\n')
                git("add", "Cargo.toml")
                git("-c", "user.name=Release test", "-c", "user.email=release@example.invalid",
                    "commit", "-m", "release-only metadata")
                git("update-ref", "refs/remotes/origin/release/0.1.1", "HEAD")
                release.prepare(args)
                with self.assertRaisesRegex(ValueError, "workspace version"):
                    release.prepare(SimpleNamespace(publish=True, tag="v0.2.0"))
                (root / "Cargo.toml").write_text('[workspace.package]\nversion = "0.1.1"\n# later work\n')
                git("add", "Cargo.toml")
                git("-c", "user.name=Release test", "-c", "user.email=release@example.invalid",
                    "commit", "-m", "unreleased work")
                git("update-ref", "refs/remotes/origin/main", "HEAD")
                with self.assertRaises(subprocess.CalledProcessError):
                    release.prepare(args)


class ReleaseNotesTests(unittest.TestCase):
    def notes(self, entries):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "tools/release").mkdir(parents=True)
            (root / "tools/checks").mkdir(parents=True)
            script = root / "tools/release/notes.py"
            script.write_bytes((release.ROOT / "tools/release/notes.py").read_bytes())
            release.write_json(root / "tools/checks/trade-offs.json", {"entries": entries})
            (root / "generated.md").write_text("* Merged change\n")
            subprocess.run([sys.executable, "-B", str(script), str(root / "generated.md"), str(root / "notes.md"),
                            "--tag", "v0.6.0", "--alpha", "true"], check=True)
            return (root / "notes.md").read_text()

    def test_notes_state_each_accepted_loss_in_its_own_words(self):
        notes = self.notes([{"cause": "internal", "gained": "Leaning holes open", "gained_parts": 4,
                             "lost": "a touching hole is refused", "lost_parts": ["replay/3"],
                             "why": "Contact has no rule yet."}])
        self.assertIn("- Leaning holes open (4 parts). Lost: a touching hole is refused (1 parts). "
                      "Contact has no rule yet.\n", notes)
        self.assertNotIn("internal", notes)
        corrected = self.notes([{"cause": "internal", "corrected_parts": ["replay/3"],
                                 "why": "The old volume counted a hole twice."}])
        self.assertIn("- Corrected on 1 parts. The old volume counted a hole twice.\n", corrected)
        self.assertIn("blob/v0.6.0/docs/archive/milestones/M6.md", notes)
        self.assertTrue(notes.endswith("## Merged pull requests\n\n* Merged change\n"))

    def test_notes_state_a_release_with_no_loss(self):
        self.assertIn("No earlier answer got worse", self.notes([]))


if __name__ == "__main__":
    unittest.main()
