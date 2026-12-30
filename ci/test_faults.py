"""Every planted fault still has its place in the code."""
import json
import pathlib
import runpy
import unittest

HERE = pathlib.Path(__file__).resolve().parent
PLANT = runpy.run_path(str(HERE / 'plant-faults.py'))


class Faults(unittest.TestCase):
    def test_every_fault_has_its_place(self):
        faults = json.loads((HERE / 'faults.json').read_text())['faults']
        _, wrong = PLANT['plan'](HERE.parent, faults)
        self.assertEqual(wrong, [])

    def test_a_fault_that_never_sleeps_or_has_no_place_is_told(self):
        fault = {'name': 'a', 'changes': [{'file': 'ci/run', 'find': 'no such text', 'put': 'FAULT'}]}
        awake = {'name': 'b', 'changes': [{'file': 'ci/run', 'find': 'set -euo', 'put': 'x'}]}
        _, wrong = PLANT['plan'](HERE.parent, [fault, awake])
        self.assertEqual(len(wrong), 2)


if __name__ == '__main__':
    unittest.main()
