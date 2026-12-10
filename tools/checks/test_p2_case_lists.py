"""The P2 case lists: the committed page matches its data, and nothing is agreed."""

import importlib.util
import json
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[2]
SPEC = importlib.util.spec_from_file_location("p2_lists", ROOT / "tools/kernel-cases/lists.py")
lists = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(lists)


class CaseListTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = json.loads(lists.OUT_JSON.read_text())
        cls.judged = json.loads((lists.HERE / "judgements.json").read_text())

    def test_page_is_rendered_from_the_data(self):
        self.assertEqual(lists.OUT_MD.read_text(), lists.render(self.data))
        self.assertEqual(lists.OUT_JSON.read_text(), lists.dump(self.data))

    def test_every_case_is_sorted_once_and_none_is_agreed(self):
        self.assertTrue(self.data["status"].startswith("proposed"))
        for area, count in lists.COUNTS.items():
            ids = [item["id"] for item in self.data[area]]
            self.assertEqual(len(ids), count, area)
            self.assertEqual(len(set(ids)), count, area)
            for item in self.data[area]:
                self.assertIn(item["tier"], lists.TIERS, item["id"])
                self.assertNotIn("agreed", json.dumps(item), item["id"])

    def test_tiers_carry_what_they_promise(self):
        for area in lists.COUNTS:
            for item in self.data[area]:
                name = item["id"]
                if item["tier"] == "not-proposed":
                    self.assertIn(item["where"], lists.ELSEWHERE, name)
                    continue
                for reason in item["reasons"]:
                    self.assertIn(reason, lists.REASONS, name)
                outcome = item["catallax"]["outcome"]
                if item["tier"] == "after-derivation":
                    self.assertTrue(item["reasons"], name)
                    self.assertEqual(outcome, "to derive", name)
                elif area == "extent":
                    self.assertIn(outcome, ("solid", "refusal"), name)
                else:
                    self.assertEqual(item["reasons"], [], name)
                    self.assertEqual(outcome, "solid", name)
                    self.assertIn("volume_mm3", item["catallax"], name)

    def test_every_judgement_names_a_listed_case(self):
        for area in lists.COUNTS:
            ids = {item["id"] for item in self.data[area]}
            self.assertLessEqual(set(self.judged[area]), ids, area)


if __name__ == "__main__":
    unittest.main()
