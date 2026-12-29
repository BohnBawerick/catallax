"""The merge test's list, its filter and its report agree."""
import importlib.util
import pathlib
import tempfile
import unittest

spec = importlib.util.spec_from_file_location('merge_tests', pathlib.Path(__file__).with_name('merge-tests.py'))
merge_tests = importlib.util.module_from_spec(spec)
spec.loader.exec_module(merge_tests)

ITEMS = [{'item': 'Holes', 'proof': 'A block', 'truth': 'A formula',
          'tests': ['catallax-features no_such_file::no_such_test', 'catallax-mesh preview::table::nor_this_one']}]


class MergeTests(unittest.TestCase):
    def test_a_failed_test_breaks_its_item(self):
        self.assertEqual(merge_tests.verdict(ITEMS, {test: True for test in ITEMS[0]['tests']}), [])
        broken = '\n'.join(merge_tests.verdict(ITEMS, {ITEMS[0]['tests'][0]: False}))
        self.assertIn('Holes', broken)
        self.assertIn('no_such_file::no_such_test failed', broken)
        self.assertNotIn('preview::table', broken)

    def test_slow_tests_run_only_when_listed(self):
        quick = merge_tests.quick(ITEMS, {'catallax-app other::slow': 9.0, ITEMS[0]['tests'][0]: 9.0})
        self.assertTrue(quick.startswith(f'({merge_tests.chosen(ITEMS)}) | not ('))
        self.assertIn('(package(=catallax-app) & (test(=other::slow)))', quick)

    def test_the_report_names_a_test_as_the_list_does(self):
        report = '''<testsuites><testsuite name="s">
            <testcase name="holes::blind" classname="catallax-features::suite" time="0.5"/>
            <testcase name="blind" classname="catallax-features::holes" time="3"><failure/></testcase>
            <testcase name="tests::a" classname="catallax-mesh" time="1"/>
            <testcase name="tests::b" classname="catallax-cli::bin/catallax" time="1"/>
            </testsuite></testsuites>'''
        with tempfile.TemporaryDirectory() as folder:
            path = pathlib.Path(folder) / 'junit.xml'
            path.write_text(report)
            ran = list(merge_tests.cases(path))
        self.assertEqual(ran, [('catallax-features holes::blind', 0.5, True), ('catallax-features holes::blind', 3.0, False),
                               ('catallax-mesh tests::a', 1.0, True), ('catallax-cli tests::b', 1.0, True)])

    def test_the_list_and_the_page_agree(self):
        self.assertEqual(merge_tests.problems(merge_tests.items()), [])

    def test_a_missing_and_a_repeated_test_are_told(self):
        self.assertIn('is not there', '\n'.join(merge_tests.problems(ITEMS)))
        twice = [{**ITEMS[0], 'tests': ITEMS[0]['tests'][:1] * 2}]
        self.assertIn('listed twice', '\n'.join(merge_tests.problems(twice)))


if __name__ == '__main__':
    unittest.main()
