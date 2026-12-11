"""Runner routing and package failures must preserve every check."""
import importlib.util
import os
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[2]


def load(name, filename):
    spec = importlib.util.spec_from_file_location(name, ROOT / 'ci' / filename)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


routing = load('runner_route', 'runner-route.py')
deps = load('install_edit_deps', 'install-edit-deps.py')


class RunnerTests(unittest.TestCase):
    def setUp(self):
        self.env = dict(TRUSTED_EVENT='true', BOAT_ALLOWED='true',
                        USE_LOCAL_RUNNERS='true', USE_BOAT='true',
                        LOCAL_OK_AT='1000', BOAT_OK_AT='1000', GITHUB_RUN_ATTEMPT='1')

    def test_fresh_leases_route_only_light_jobs_locally(self):
        result = routing.route(self.env, 1420)
        self.assertIn('ci-linux-local', result['light'])
        self.assertEqual(result['boat'], 'true')
        workflow = (ROOT / '.github/workflows/check.yml').read_text()
        scoreboard = workflow.split('  scoreboard:\n', 1)[1].split('\n  # Preserve', 1)[0]
        self.assertIn("needs.select.outputs.boat == 'true'", scoreboard)
        self.assertNotIn('outputs.light', scoreboard)

    def test_stale_missing_malformed_and_future_leases_fall_back(self):
        for stamp in ('0', '679', '1101', '', None, 'true', 'NaN'):
            with self.subTest(stamp=stamp):
                result = routing.route(dict(self.env, LOCAL_OK_AT=stamp, BOAT_OK_AT=stamp), 1100)
                self.assertEqual(result, {'light': ['ubuntu-latest'], 'boat': 'false'})

    def test_forks_disabled_switches_and_reruns_use_github(self):
        for change in (dict(TRUSTED_EVENT='false'), dict(GITHUB_RUN_ATTEMPT='2'),
                       dict(USE_LOCAL_RUNNERS='false', USE_BOAT='false')):
            self.assertEqual(routing.route(dict(self.env, **change), 1100),
                             {'light': ['ubuntu-latest'], 'boat': 'false'})
        self.assertEqual(routing.route(dict(self.env, BOAT_ALLOWED='false'), 1100)['boat'], 'false')

    def test_watchdog_metadata_and_full_rerun_paths(self):
        subprocess.run(['node', '--test', str(ROOT / 'ci/runner-fallback.test.cjs')], check=True)


class PackageTests(unittest.TestCase):
    def attempt(self, outcomes, perf=True):
        calls, delays = [], []

        def run(command):
            calls.append(command)
            return next(outcomes)

        with tempfile.TemporaryDirectory() as directory:
            cache = Path(directory)
            result = deps.install(cache, 'resolute', run=run, sleep=delays.append, has_perf=lambda: perf)
            source = (cache / 'sources.list').read_text() if (cache / 'sources.list').exists() else ''
        return result, calls, delays, source

    def test_cache_needs_no_network_or_update(self):
        result, calls, delays, source = self.attempt(iter([True]))
        self.assertEqual(result, {'status': 'ready', 'source': 'cache'})
        self.assertEqual(len(calls), 1)
        self.assertIn('--no-download', calls[0])
        self.assertIn('linux-perf', calls[0])
        self.assertEqual((delays, source), ([], ''))

    def test_perf_package_requires_an_apt_candidate(self):
        for candidate, available in (('(none)', False), ('7.0.0-14.14', True)):
            with self.subTest(candidate=candidate), tempfile.TemporaryDirectory() as directory:
                calls = []
                policy = subprocess.CompletedProcess(
                    [], 0, stdout=f'linux-perf:\n  Installed: (none)\n  Candidate: {candidate}\n')
                with patch.object(deps.subprocess, 'run', return_value=policy):
                    result = deps.install(Path(directory), 'noble',
                                          run=lambda call: calls.append(call) or True)
                self.assertEqual(result['source'], 'cache')
                self.assertIn('linux-tools-generic', calls[0])
                self.assertEqual('linux-perf' in calls[0], available)

    def test_dns_failure_moves_to_an_independent_signed_mirror(self):
        result, calls, delays, source = self.attempt(iter([False, False, True, True]))
        self.assertEqual(result['source'], deps.MIRRORS[1])
        self.assertEqual(delays, [10])
        self.assertIn('signed-by=/usr/share/keyrings/ubuntu-archive-keyring.gpg', source)
        self.assertIn('resolute-security', source)
        self.assertIn('APT::Update::Error-Mode=any', calls[1])
        self.assertTrue(all('--allow-unauthenticated' not in call for call in calls))

    def test_restored_cache_uses_the_mirror_that_supplied_its_indices(self):
        with tempfile.TemporaryDirectory() as directory:
            cache = Path(directory)
            source = cache / 'sources.list'
            source.write_text('deb https://mirrors.edge.kernel.org/ubuntu resolute main\n')
            calls = []
            result = deps.install(cache, 'resolute', run=lambda call: calls.append(call) or True,
                                  has_perf=lambda: True)
            self.assertEqual(result['source'], 'cache')
            self.assertIn(f'Dir::Etc::sourcelist={source}', calls[0])

    def test_archive_fetch_failure_also_changes_mirror(self):
        result, calls, delays, _ = self.attempt(iter([False, True, False, True, True]), perf=False)
        self.assertEqual(result['source'], deps.MIRRORS[1])
        self.assertNotIn('linux-perf', calls[-1])
        self.assertEqual(delays, [10])

    def test_exhaustion_is_infrastructure_and_never_success(self):
        result, calls, delays, _ = self.attempt(iter([False] * 4))
        self.assertEqual(result['status'], 'infrastructure-unavailable')
        self.assertEqual(delays, [10, 20])
        self.assertEqual(len(calls), 4)


class CrashCaptureTests(unittest.TestCase):
    def report(self, directory, cores, apparent_size=None):
        temp = Path(directory)
        (temp / 'cores').mkdir()
        for name in cores:
            (temp / 'cores' / name).write_bytes(b'core')
            if apparent_size:
                os.truncate(temp / 'cores' / name, apparent_size)
        (temp / 'bin').mkdir()
        gdb = temp / 'bin' / 'gdb'
        gdb.write_text(f'#!/bin/sh\nprintf "%s\\n" "$@" > {temp / "gdb-args"}\necho "Thread 1"\n')
        gdb.chmod(0o755)
        result = subprocess.run([str(ROOT / 'ci/crash-capture'), 'report', str(temp / 'cores')],
                                env={'PATH': f'{temp / "bin"}:/usr/bin:/bin',
                                     'GITHUB_OUTPUT': str(temp / 'output')},
                                capture_output=True, text=True, check=True)
        read = lambda name: (temp / name).read_text() if (temp / name).exists() else None
        return result.stdout, read('gdb-args'), read('output')

    def test_a_core_gets_every_thread_backtrace_and_none_costs_nothing(self):
        with tempfile.TemporaryDirectory() as directory:
            stdout, args, output = self.report(directory, ['core.77.!bin!sh'])
            self.assertIn('from /bin/sh', stdout)
            self.assertIn('Thread 1', stdout)
            self.assertIn('thread apply all bt', args)
            self.assertEqual(args.splitlines()[-2:], ['/bin/sh', f'{directory}/cores/core.77.!bin!sh'])
            self.assertEqual(output, 'upload=true\n')
        with tempfile.TemporaryDirectory() as directory:
            stdout, args, output = self.report(directory, [])
            self.assertEqual((stdout, args, output), (f'crash-capture: no core files in {directory}/cores\n',
                                                      None, None))

    def test_a_sparse_core_counts_its_blocks_on_disk_not_its_apparent_size(self):
        with tempfile.TemporaryDirectory() as directory:
            _, _, output = self.report(directory, ['core.77.!bin!sh'], apparent_size=2 << 30)
            self.assertEqual(output, 'upload=true\n')


if __name__ == '__main__':
    unittest.main()
