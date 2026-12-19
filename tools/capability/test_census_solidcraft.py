"""SolidCraft's census rows: how an open is classified and what text is published."""
import sys
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / 'census'))
import solidcraft  # noqa: E402


def opened(exit=0, termination=None, bodies=(), unmeasured=None):
    report = {'bodies': [dict(b) for b in bodies]}
    if unmeasured:
        report['unmeasured_bodies'] = unmeasured
    return {'termination': termination, 'exit': exit, 'report': report if exit == 0 else None}


CLOSED = {'closed': True, 'volume_mm3': 1.0}
OPEN = {'closed': False}


class ClassifyTests(unittest.TestCase):
    def test_every_body_closed_and_counted_is_complete(self):
        self.assertEqual(solidcraft.classify(opened(bodies=[CLOSED, CLOSED]), 2), 'complete')
        self.assertEqual(solidcraft.classify(opened(bodies=[CLOSED]), None), 'complete')

    def test_an_open_body_or_an_unmeasured_body_is_partial(self):
        self.assertEqual(solidcraft.classify(opened(bodies=[CLOSED, OPEN]), 2), 'partial')
        self.assertEqual(solidcraft.classify(opened(bodies=[CLOSED], unmeasured=[{'body': 'x'}]), 1), 'partial')
        self.assertEqual(solidcraft.classify(opened(bodies=[]), 1), 'partial')

    def test_fewer_solids_than_the_source_is_not_complete(self):
        self.assertEqual(solidcraft.classify(opened(bodies=[CLOSED]), 3), 'body_count_differs')

    def test_failures_keep_their_reason(self):
        self.assertEqual(solidcraft.classify(opened(exit=1), 1), 'failed')
        self.assertEqual(solidcraft.classify(opened(exit=None, termination='timeout'), 1), 'timeout')
        self.assertEqual(solidcraft.classify(opened(exit=None, termination='out_of_memory'), 1), 'out_of_memory')


class TextTests(unittest.TestCase):
    def test_published_text_has_no_paths(self):
        line = solidcraft.public_text(' solid #7 in /home/someone/census/00000002.step: seam added', Path('/home/someone/census/00000002.step'))
        self.assertNotIn('/home', line)
        self.assertIn('seam added', line)

    def test_stated_tolerance_is_the_largest_length_uncertainty(self):
        data = (b"#8=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(8.E-5),#5,'distance_accuracy_value','');\n"
                b"#9=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-6),#5,'distance_accuracy_value','');\n")
        self.assertEqual(solidcraft.stated_tolerance(data), 8e-5)
        self.assertIsNone(solidcraft.stated_tolerance(b'#1=PRODUCT();'))


if __name__ == '__main__':
    unittest.main()
