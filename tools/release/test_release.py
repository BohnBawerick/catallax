"""A release comes only from its own checked branch, and its notes say what they should."""
import os
import subprocess
import sys
from types import SimpleNamespace
import unittest

from pathlib import Path
import tempfile
from unittest.mock import patch

import release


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


class PreviousReleaseTests(unittest.TestCase):
    def test_notes_start_at_the_version_before_though_it_is_no_ancestor(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)

            def git(*args):
                subprocess.run(["git", "-c", "user.name=Release test", "-c", "user.email=release@example.invalid",
                                *args], cwd=root, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)

            git("init", "-b", "main")
            git("commit", "--allow-empty", "-m", "first")
            git("tag", "v0.4.0")
            for version in ("0.9.0", "0.10.0"):
                git("checkout", "-b", f"release/{version}", "main")
                git("commit", "--allow-empty", "-m", version)
                git("tag", f"v{version}")
            git("tag", "v0.10.0-draft")
            git("checkout", "main")
            with patch.object(release, "ROOT", root):
                self.assertEqual(release.previous_tag("v0.11.0"), "v0.10.0")
                self.assertEqual(release.previous_tag("v0.10.0"), "v0.9.0")
                self.assertEqual(release.previous_tag("v0.4.0"), "")


class ReleaseNotesTests(unittest.TestCase):
    def test_notes_name_the_release_and_end_with_its_changes(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "generated.md").write_text("* Merged change\n")
            subprocess.run([sys.executable, "-B", str(release.ROOT / "tools/release/notes.py"), str(root / "generated.md"),
                            str(root / "notes.md"), "--tag", "v0.6.0", "--alpha", "true"], check=True)
            notes = (root / "notes.md").read_text()
        self.assertIn("blob/v0.6.0/docs/archive/milestones/M6.md", notes)
        self.assertTrue(notes.endswith("## Merged pull requests\n\n* Merged change\n"))


if __name__ == "__main__":
    unittest.main()
