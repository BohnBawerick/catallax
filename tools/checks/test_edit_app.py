"""The edits job builds the released application from this repository alone."""
import importlib.util
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest
from unittest import mock

import edit_speed

ROOT = Path(__file__).resolve().parents[2]
WORKFLOW = ROOT / '.github/workflows/rounded-step-speed.yml'


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


edit_app = load('edit_app', ROOT / 'ci/edit-app.py')


def git(root, *args):
    return subprocess.run(['git', '-C', str(root), *args], check=True, capture_output=True,
                          text=True).stdout


def refused(test, out, **options):
    """Unpack must fail; git's own message stays out of the test log."""
    run = subprocess.run

    def quiet(*args, **kwargs):
        if not kwargs.get('capture_output'):
            kwargs.setdefault('stderr', subprocess.PIPE)
        return run(*args, **kwargs)

    with mock.patch.object(edit_app.subprocess, 'run', quiet):
        with test.assertRaises(subprocess.CalledProcessError):
            edit_app.unpack(out, **options)


class ReleasedSourceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.directory = tempfile.TemporaryDirectory()
        cls.addClassCleanup(cls.directory.cleanup)
        cls.app = Path(cls.directory.name) / 'app'
        cls.files = edit_app.unpack(cls.app)

    def test_head_is_the_released_commit(self):
        self.assertEqual(git(self.app, 'rev-parse', 'HEAD').strip(), edit_app.COMMIT)
        self.assertEqual(edit_speed.released_commit(self.app), edit_app.COMMIT)

    def test_checkout_holds_exactly_the_released_files_the_job_reads(self):
        found = sorted(str(path.relative_to(self.app)) for path in self.app.rglob('*')
                       if path.is_file() and '.git' not in path.relative_to(self.app).parts)
        self.assertEqual(found, sorted(self.files))
        self.assertTrue(edit_app.FILES <= set(found))
        self.assertIn('crates/soliddraft-cli/src/main.rs', found)
        self.assertIn('crates/soliddraft-app/assets/fonts/LICENSE-Inter.txt', found)
        self.assertFalse([path for path in found if '/tests/' in path])
        # Every file is the released one: the index entries match the commit.
        self.assertEqual(git(self.app, 'diff', '--name-only', 'HEAD', '--', *found), '')
        self.assertEqual(git(self.app, 'diff', '--name-only', '--', *found), '')

    def test_only_listed_files_and_crate_sources_outside_tests_are_kept(self):
        for path in ('Cargo.lock', 'ci/run-scenarios.py', 'crates/soliddraft-model/src/lib.rs',
                     'crates/soliddraft-drawing/fonts/Inter-Regular.ttf',
                     'crates/soliddraft-web/index.html'):
            self.assertTrue(edit_app.kept(path), path)
        for path in ('crates/soliddraft-model/tests/values.rs', 'ci/test_scenarios.py',
                     'ci/scenarios/assembly.json', 'site/index.html', 'README.md', 'crates'):
            self.assertFalse(edit_app.kept(path), path)

    def test_pack_holds_no_object_the_checkout_does_not_use(self):
        stored = set(git(self.app, 'cat-file', '--batch-all-objects',
                         '--batch-check=%(objectname)').split())
        expected, _ = edit_app.released(self.app)
        self.assertEqual(stored, expected)

    def test_scenarios_hold_the_five_paired_edits(self):
        for name, targets in edit_speed.TARGETS.items():
            steps = json.loads((self.app / f'ci/scenarios/{name}.json').read_text())['steps']
            for number, tool in targets.items():
                self.assertEqual(steps[number - 1]['tool'], tool, f'{name} {number}')

    def test_released_source_has_every_line_the_driver_rewrites(self):
        with tempfile.TemporaryDirectory() as directory:
            app = Path(directory) / 'app'
            shutil.copytree(self.app, app)
            adapter = app / 'crates/soliddraft-kernel-catallax'
            original = edit_speed.prepare(app, 1_800_000_000)
            self.assertEqual(original, (self.app / 'crates/soliddraft-kernel-catallax/Cargo.toml').read_text())
            self.assertIn('let secs = 1800000000u64;',
                          (app / 'crates/soliddraft-app/src/drawing/mod.rs').read_text())
            self.assertIn('CATALLAX_EDIT_DISPLAY_EVIDENCE',
                          (app / 'crates/soliddraft-cli/src/screenshot.rs').read_text())
            for revision, sha in (('baseline', 'a' * 40), ('candidate', 'b' * 40)):
                kernel = Path(directory) / revision
                edit_speed.depend_on(app, original, kernel, sha)
                manifest = (adapter / 'Cargo.toml').read_text()
                self.assertEqual(manifest.count(f'path = "{kernel / "crates"}/catallax-'), 13)
                self.assertNotIn('git = ', manifest)
                self.assertIn(f'pub const CATALLAX_REVISION: &str = "{sha}";',
                              (adapter / 'src/lib.rs').read_text())
            # The released runner records the commit and reads this listing beside itself.
            self.assertEqual(edit_speed.released_commit(app), edit_app.COMMIT)
            runner = (app / 'ci/run-scenarios.py').read_text()
            self.assertIn('with_name("known-over-budget.json")', runner)
            self.assertIn('"rev-parse", "HEAD"', runner)


class RefusedPackTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)

    def test_a_damaged_pack_is_refused(self):
        data = bytearray(edit_app.PACK.read_bytes())
        data[len(data) // 2] ^= 1
        damaged = self.root / 'damaged.pack'
        damaged.write_bytes(data)
        refused(self, self.root / 'app', pack=damaged)

    def test_a_pack_of_another_commit_is_refused(self):
        other = self.root / 'other'
        other.mkdir()
        git(other, 'init', '--quiet')
        (other / 'Cargo.toml').write_text('[workspace]\n')
        git(other, 'add', 'Cargo.toml')
        git(other, '-c', 'user.name=Test', '-c', 'user.email=test@example.invalid',
            'commit', '--quiet', '--no-verify', '-m', 'another commit')
        commit = git(other, 'rev-parse', 'HEAD').strip()
        edit_app.pack(other, self.root / 'other.pack', commit)
        self.assertEqual(edit_app.unpack(self.root / 'same', self.root / 'other.pack', commit),
                         ['Cargo.toml'])
        refused(self, self.root / 'app', pack=self.root / 'other.pack')

    def test_a_pack_that_lacks_a_released_file_is_refused(self):
        whole = self.root / 'whole'
        edit_app.unpack(whole)
        objects, _ = edit_app.released(whole)
        missing = git(whole, 'rev-parse', 'HEAD:Cargo.lock').strip()
        partial = self.root / 'partial.pack'
        with partial.open('wb') as data:
            subprocess.run(['git', '-C', str(whole), 'pack-objects', '--stdout', '--quiet'],
                           input=''.join(f'{name}\n' for name in sorted(objects - {missing})).encode(),
                           stdout=data, check=True)
        refused(self, self.root / 'app', pack=partial)


class WorkflowTests(unittest.TestCase):
    def test_edits_job_reads_the_application_from_this_repository_only(self):
        workflow = WORKFLOW.read_text()
        edits = workflow.split('\n  edits:\n', 1)[1]
        self.assertNotIn('repository:', workflow)
        unpack = ('        run: |\n'
                  '          # A self-hosted runner keeps its workspace between jobs.\n'
                  '          rm -rf app\n'
                  '          python3 -B workflow/ci/edit-app.py unpack --out app\n')
        self.assertEqual(edits.count(unpack), 1)
        before, after = edits.split(unpack)
        # The pack and its reader come from the merge revision, like the driver.
        for path in ('ci/edit-app.py', 'ci/edit-app/'):
            self.assertIn(f'            {path}\n', before)
        self.assertNotIn('--app app', before)
        self.assertNotIn('app ->', before)
        self.assertIn('app -> ${{ steps.app-cache.outputs.target }}', after)
        self.assertEqual(after.count('--app app'), 5)

    def test_a_change_to_the_kept_source_runs_the_job(self):
        paths = WORKFLOW.read_text().split('\npermissions:', 1)[0]
        for path in ('ci/edit-app.py', 'ci/edit-app/**', 'tools/checks/test_edit_app.py'):
            self.assertIn(f"      - '{path}'\n", paths)


if __name__ == '__main__':
    unittest.main()
