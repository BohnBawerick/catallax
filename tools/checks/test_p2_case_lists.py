"""Check the proposed P2 lists and their generated evidence."""

import importlib.util
import json
import math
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
        cls.inputs = json.loads(Path(__file__).with_name("p2-case-inputs.json").read_text())
        cls.judged = json.loads((lists.HERE / "judgements.json").read_text())

    def test_page_is_rendered_from_the_data(self):
        self.assertEqual(lists.OUT_MD.read_text(), lists.render(self.data, self.judged["extent_notes"]))
        self.assertEqual(lists.OUT_JSON.read_text(), lists.dump(self.data))

    def test_only_the_reviewed_data_is_agreed(self):
        reviewed = self.data.copy()
        status = reviewed.pop("status")
        self.assertEqual(lists.agreement_status(reviewed), status)

        fillets = reviewed["fillets"].copy()
        fillets[0] = {**fillets[0], "tier": "not-proposed", "where": "SolidDraft"}
        shells = reviewed["shell"].copy()
        shells[0] = {**shells[0], "catallax": {**shells[0]["catallax"], "volume_mm3": "3481"}}
        extents = reviewed["extent"].copy()
        extents[extents.index("extrude_to_a_cylinder_follows_it")] = "replacement_extent_case"

        for field, change in (
            ("fillets", fillets),
            ("shell", shells),
            ("extent", extents),
            ("solidcraft", {**reviewed["solidcraft"], "commit": "0" * 40}),
        ):
            with self.subTest(field=field):
                data = {**reviewed, field: change}
                data["status"] = lists.agreement_status(data)
                self.assertEqual(json.loads(lists.dump(data))["status"],
                                 "proposed: the owner has not agreed these lists")
                page = lists.render(data, self.judged["extent_notes"])
                self.assertEqual(page.splitlines()[0], "# P2: proposed case lists for 6.3, 6.2 and 6.9")
                self.assertIn("**These lists await owner agreement.**", page)
                self.assertIn("## 6.9 extent (100 proposed tests)", page.splitlines())

    def test_every_case_is_sorted_once_and_the_lists_are_agreed(self):
        self.assertEqual(self.data["status"], "agreed: the owner agreed these lists as proposed on 10 December 2026")
        for area, count in (("fillets", 370), ("shell", 72)):
            ids = [item["id"] for item in self.data[area]]
            self.assertEqual(len(ids), count, area)
            self.assertEqual(len(set(ids)), count, area)
            for item in self.data[area]:
                self.assertIn(item["tier"], lists.TIERS, item["id"])
        names = self.data["extent"]
        self.assertEqual(len(names), 100)
        self.assertEqual(len(set(names)), 100)
        self.assertTrue(all(name.isidentifier() for name in names))
        self.assertIn("cut_to_a_round_from_the_far_side_ends_at_the_round", names)

    def test_tiers_carry_what_they_promise(self):
        for area in ("fillets", "shell"):
            for item in self.data[area]:
                name = item["id"]
                if item["tier"] == "not-proposed":
                    self.assertIn(item["where"], self.data["elsewhere"], name)
                    continue
                for reason in item["reasons"]:
                    self.assertIn(reason, self.data["reasons"], name)
                if item["tier"] == "after-derivation":
                    self.assertTrue(item["reasons"], name)
                    self.assertEqual(item["catallax"], {"outcome": "to derive"}, name)
                else:
                    self.assertEqual(item["reasons"], [], name)
                    self.assertEqual(item["catallax"]["outcome"], "solid", name)
                    self.assertIn("volume_mm3", item["catallax"], name)

    def test_two_distance_planar_chamfer_matches_recipe_4_6(self):
        name = "every-chamfer-box-edge-two-distances-3-1"
        expected = {"source": "analytic", "volume_mm3": 23940.0, "body_count": 1}
        entry = {
            "case": name,
            "what": "A planar box edge, with an unrelated spline feature nearby.",
            "calls": [
                {"op": "copy", "inputs": ["b0"], "outputs": ["b1"]},
                {
                    "op": "chamfer_sides",
                    "inputs": ["b1"],
                    "params": {"edges": {"picked": [{"index": 0, "at": [[0, 0, 20], [40, 0, 20]]}]},
                               "distance": 3, "second": {"distance": 1}},
                },
            ],
            "expected": expected,
        }
        body = {
            "edges": [{"curve": {"kind": "line"}, "uses": [{"face": 0}, {"face": 1}]}],
            "faces": [{"surface": {"kind": k}} for k in ("plane", "plane", "cylinder")],
        }
        item = lists.fillet_entry(entry, {"b0": body}, self.judged["fillets"])
        self.assertEqual((item["list"], item["tier"], item["operation"]), ("6.3", "proposed", "chamfer"))
        self.assertEqual(float(item["catallax"]["volume_mm3"]), 40 * 30 * 20 - 3 * 1 / 2 * 40)
        self.assertEqual(item["catallax"]["body_count"], 1)
        self.assertEqual(item, next(i for i in self.data["fillets"] if i["id"] == name))

    def test_two_distance_circular_chamfer_matches_recipe_4_6(self):
        name = "2797-chamfer-two-distances-circular-rim"
        entry = {
            "case": name,
            "calls": [{
                "op": "chamfer_sides",
                "inputs": ["b0"],
                "params": {
                    "edges": {"picked": [{"index": 0}]},
                    "distance": 1,
                    "first": [0, 0, 1],
                    "second": {"distance": 0.5},
                },
            }],
            "expected": {"source": "analytic", "volume_mm3": 52.35987755982988, "body_count": 1},
        }
        body = {
            "edges": [{"curve": {"kind": "circle"}, "uses": [{"face": 0}, {"face": 1}]}],
            "faces": [{"surface": {"kind": "plane"}}, {"surface": {"kind": "cylinder"}}],
        }
        item = lists.fillet_entry(entry, {"b0": body}, self.judged["fillets"])
        self.assertEqual(item["tier"], "proposed")
        cylinder = math.pi * 3**2 * 2
        removed = 0.5 * 1 * 0.5 * 2 * math.pi * (3 - 1 / 3)
        self.assertAlmostEqual(float(item["catallax"]["volume_mm3"]), cylinder - removed)
        self.assertEqual(item, next(i for i in self.data["fillets"] if i["id"] == name))

    def test_pinned_cases_route_by_contacts_and_trace(self):
        by_id = {i["id"]: i for i in self.data["fillets"]}
        self.assertEqual(by_id["814-chamfer-hex-hole-corners"]["tier"], "proposed")
        self.assertEqual(by_id["1488-fillet-slab-end-after-nudged-loft-join"]["list"], "6.3")
        self.assertEqual(by_id["4141-fillet-corner-after-wedge-cut-beside-bspline"]["list"], "6.3")
        for name in (
            "15858-round-circle-loft-larger-end-rim",
            "14755-round-between-cone-and-plane-chamfers",
            "1207-fillet-bar-top-edge-after-boss-arc-round-r0-5",
            "1207-fillet-bar-top-edge-after-boss-arc-round",
            "every-block-cylinder-crease-top-edge-after-arc-round-r1",
            "report-peg-concave-round-r3-then-front-round-r1-5",
            "report-peg-concave-round-then-front-round-r2",
            "851-fillet-arc-then-top-front",
            "23831-round-fold-and-cove-chain-meet-where-the-cove-is-split",
        ):
            item = by_id[name]
            self.assertEqual((item["list"], item["catallax"]), ("6.3", {"outcome": "to derive"}), name)
        self.assertEqual(by_id["15858-round-spline-loft-larger-end-rim"]["list"], "6.2")
        bent = by_id["1213-round-end-circle-of-bent-tube"]
        self.assertEqual(bent["list"], "6.2")
        self.assertEqual(bent["catallax"], {"outcome": "to derive"})
        curvature = by_id["9-fillet-corner-curvature-with-reduce-fit"]
        self.assertEqual((curvature["list"], curvature["trace"]), ("6.13", "missing"))
        thin_wall = by_id["1668-fillet-outer-top-edge-of-thin-wall-r7-past-inside-corner"]
        self.assertEqual(thin_wall["list"], "6.3")
        self.assertIn("missing-trace", thin_wall["reasons"])
        smooth = by_id["896-fillet-smooth-seam-refused"]
        self.assertIn("smooth-edge", smooth["reasons"])
        self.assertEqual(float(by_id["1080-chamfer-beside-openings-fits"]["catallax"]["volume_mm3"]),
                         4000 - 4 * 4 / 2 * 20)

    def test_pinned_post_boolean_entries(self):
        by_id = {i["id"]: i for i in self.data["fillets"]}
        for name in (
            "19684-fillet-spline-rim-notched-at-its-seam-r0-12",
            "24997-round-spline-rim-beside-a-boss-r0-69",
            "24997-round-spline-rim-beside-a-boss-r0-8",
        ):
            self.assertEqual(by_id[name]["list"], "6.2", name)
            self.assertEqual(by_id[name]["catallax"], {"outcome": "to derive"}, name)
        chamfer = by_id["19691-chamfer-notch-beside-a-spline-s-seam-0-4-by-0-2"]
        self.assertEqual(chamfer["list"], "6.3")
        self.assertIn("chamfer-curved", chamfer["reasons"])
        unknown = by_id["22797-chamfer-notched-top-loop-equal-4"]
        self.assertIn("missing-contacts", unknown["reasons"])
        self.assertEqual(unknown["catallax"], {"outcome": "to derive"})

    def test_contact_witness_routes_missing_boolean_operand(self):
        case = "post-boolean-blend"
        body = {
            "edges": [{"curve": {"kind": "spline"}, "uses": [{"face": 0}, {"face": 1}]}],
            "faces": [
                {"surface": {"kind": "plane"}},
                {"surface": {"kind": "spline", "points": [
                    [[0, 0, 0], [0, 1, 0]],
                    [[1, 0, 0], [1, 1, 1]],
                ]}},
            ],
        }
        for kind, expected_list in (("round", "6.2"), ("chamfer", "6.3")):
            with self.subTest(kind=kind):
                entry = {"case": case, "calls": [
                    {"op": "boolean_tagged", "inputs": ["base", "tool"], "outputs": ["cut"]},
                    {"op": "copy", "inputs": ["cut"], "outputs": ["copy"]},
                    {"op": "tagged", "inputs": ["copy"], "outputs": ["tagged"]},
                    {"op": "blend_dropping", "inputs": ["tagged"], "params": {
                        "kind": kind, "edges": {"picked": [{"index": 2}]},
                    }},
                ]}
                operands = {"base": body}
                judgement = {case: {"contact_witnesses": {"tagged": ["base", 0]}}}
                witnessed = lists.fillet_entry(entry, operands, judgement)
                unknown = lists.fillet_entry(entry, operands, {})
                self.assertEqual(witnessed["list"], expected_list)
                self.assertEqual(unknown["list"], "6.3")
                self.assertEqual("chamfer-curved" in witnessed["reasons"], kind == "chamfer")
                self.assertNotIn("chamfer-curved", unknown["reasons"])
                for item in (witnessed, unknown):
                    self.assertIn("missing-contacts", item["reasons"])
                    self.assertEqual(item["catallax"], {"outcome": "to derive"})

    def test_pinned_circle_loft_and_fit_point_loft_route_by_carrier(self):
        for name, route in (
            ("15858-round-circle-loft-larger-end-rim", "6.3"),
            ("15858-round-spline-loft-larger-end-rim", "6.2"),
        ):
            with self.subTest(case=name):
                case = self.inputs[name]
                item = lists.fillet_entry(case["entry"], case["operands"], self.judged["fillets"])
                self.assertEqual((item["list"], item["tier"]), (route, "after-derivation"))

    def test_split_spherical_rim_is_one_round(self):
        case = self.inputs["2752-fillet-rim-of-flat-cut-on-sphere"]
        entry = json.loads(json.dumps(case["entry"]))
        picked = entry["calls"][-1]["params"]["edges"]["picked"]
        picked.append(picked[0])
        item = lists.fillet_entry(entry, case["operands"], self.judged["fillets"])
        self.assertEqual(item["tier"], "proposed")
        self.assertAlmostEqual(float(item["catallax"]["volume_mm3"]), 7 * math.pi + math.pi**2 / 2)

    def test_rounded_donor_blend_volumes_use_closed_forms(self):
        by_id = {i["id"]: i for i in self.data["fillets"]}
        for name, target in (
            ("1191-fillet-both-rims-of-a-tube-top", 21609.43111658108),
            ("24294-round-corners-of-closed-over-pocket", 31840 - 40 * math.pi),
            ("5236-fillet-cylinder-end-with-its-own-radius", 8000 * math.pi / 3),
            ("5300-fillet-tube-rim-as-wide-as-its-wall", 1180.6225628532106),
        ):
            with self.subTest(case=name):
                item = by_id[name]
                self.assertEqual(item["tier"], "proposed")
                self.assertAlmostEqual(float(item["catallax"]["volume_mm3"]), target, places=8)

    def test_wall_overflow_defers_geometry_even_when_donor_has_a_formula(self):
        by_id = {i["id"]: i for i in self.data["fillets"]}
        for name in (
            "12342-round-wall-and-ledge-edges-r5-refused",
            "12342-round-wall-edge-r5-past-the-wall-refused",
        ):
            self.assertEqual(by_id[name]["reasons"], ["wall-overflow"], name)
            self.assertEqual(by_id[name]["catallax"], {"outcome": "to derive"}, name)
        self.assertEqual(by_id["12342-round-wall-and-ledge-edges-r2-5"]["tier"], "proposed")

    def test_nominal_and_numerical_shell_volumes_are_deferred(self):
        by_id = {i["id"]: i for i in self.data["shell"]}
        for name, reason in (
            ("21299-shell-tapered-box-with-rounded-corners-and-loop", "numerical-volume"),
            ("23077-thicken-sphere-patch-across-its-seam", "rim-unverified"),
            ("23077-thicken-sphere-patch-across-its-seam-r50", "rim-unverified"),
        ):
            self.assertIn(reason, by_id[name]["reasons"], name)
            self.assertEqual(by_id[name]["catallax"], {"outcome": "to derive"}, name)


if __name__ == "__main__":
    unittest.main()
