"""The committed manifests are exactly what the generator writes, and every control names a real job."""
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import scorecard  # noqa: E402
from controls import CONTROLS  # noqa: E402


class Manifests(unittest.TestCase):
    def test_committed_manifests_are_current(self):
        with tempfile.TemporaryDirectory() as directory:
            subprocess.run([sys.executable, '-B', str(HERE / 'generate.py'), '--out', directory], check=True,
                           stdout=subprocess.DEVNULL)
            for name in ('fast.json', 'deep.json'):
                with self.subTest(manifest=name):
                    self.assertEqual((Path(directory) / name).read_bytes(), (HERE / 'manifests' / name).read_bytes(),
                                     'run tools/capability/generate.py and commit the manifests')

    def test_fast_tier_shape(self):
        m = scorecard.read_json(HERE / 'manifests' / 'fast.json')
        scorecard.validate_manifest(m, scorecard.load_register())
        self.assertEqual(len(m['jobs']), 64)
        defects = [c for c in m['controls'] if c['kind'] == 'defect']
        equivalents = [c for c in m['controls'] if c['kind'] == 'equivalent']
        self.assertEqual((len(defects), len(equivalents)), (8, 3))
        jobs = {j['id']: j for j in m['jobs']}
        for control in m['controls']:
            self.assertIn(control['job'], jobs)
            self.assertIn(control['variant'], [v['name'] for v in jobs[control['job']]['variants']])
        self.assertEqual(m['controls'], json.loads(json.dumps(CONTROLS)))

    def test_deep_tier_holds_the_fast_tier(self):
        fast = scorecard.read_json(HERE / 'manifests' / 'fast.json')
        deep = scorecard.read_json(HERE / 'manifests' / 'deep.json')
        deep_jobs = {j['id']: j['sha256'] for j in deep['jobs']}
        for j in fast['jobs']:
            self.assertEqual(deep_jobs.get(j['id']), j['sha256'])
        index = json.loads((HERE / 'data' / 'ssi-corpus-index.json').read_text())
        ssi = [j for j in deep['jobs'] if j['id'].startswith('SSI-')]
        self.assertEqual(len(ssi), len(index['cases']))


if __name__ == '__main__':
    unittest.main()
