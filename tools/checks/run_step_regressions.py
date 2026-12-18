#!/usr/bin/env python3
"""Run one deterministic, duration-balanced shard of fast STEP regressions."""
import argparse
from collections import Counter
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[2]
TEST_DIR = ROOT / 'tools' / 'step-regressions'
SHARD_COUNT = 4

# Median module elapsed seconds from unittest result timestamps in the five
# latest successful main CI runs on 18 Dec 2026. New or unobserved modules use
# two seconds per discovered test as their initial estimate.
MODULE_SECONDS = {
    'test_trimmed_planar_offsets': 397.0,
    'test_boolean_face_thicken': 324.0,
    'test_g2_fillets': 265.0,
    'test_draft_oblique': 237.0,
    'test_fillet_coverage': 216.0,
    'test_p5_flanged_housing': 136.0,
    'test_p3_round_charts': 127.0,
    'test_ring_fillets': 97.0,
    'test_seam_contract': 50.0,
    'test_certified_spline_seams': 26.0,
    'test_partial_periodic_trims': 25.0,
    'test_circular_sphere_limits': 22.0,
    'test_fillet_over_fillet': 22.0,
    'test_oblique_fillets': 17.0,
    'test_polygon_limits': 15.0,
    'test_mixed_openings': 11.0,
    'test_coaxial_fillets': 6.0,
    'test_wedge_steps': 6.0,
    'test_skew_corner': 6.0,
    'test_hole_placements': 6.0,
    'test_m10_spline_boolean': 4.0,
    'test_draft_preserved_bore': 4.0,
    'test_spline_prism_shell': 4.0,
    'test_draft_preserved_boss': 4.0,
    'test_step_import': 4.0,
    'test_strip_ends': 4.0,
    'test_periodic_bands': 3.0,
    'test_open_spherical_cap': 3.0,
    'test_ball_corner': 3.0,
    'test_chamfer_corner': 3.0,
    'test_narrow_steps': 2.0,
    'test_draft_steps': 2.0,
    'test_oblique_cylinder_shell': 2.0,
    'test_numerical_step': 2.0,
    'test_fillet_oblique_cone': 1.0,
    'test_spline_cap_shell': 1.0,
    'test_draft_annular': 1.0,
    'test_loopless_faces': 1.0,
    'test_sub_tolerance_edges': 1.0,
    'test_spline_sweeps': 1.0,
    'test_saved_view_consumer': 0.0,
    'test_census_void_roots': 0.0,
}


def flatten(suite):
    for item in suite:
        if isinstance(item, unittest.TestSuite):
            yield from flatten(item)
        else:
            yield item


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--shard', type=int, required=True, choices=range(1, SHARD_COUNT + 1))
    args = parser.parse_args()

    sys.path[:0] = [str(ROOT), str(TEST_DIR)]
    suite = unittest.defaultTestLoader.discover(
        str(TEST_DIR), pattern='test*.py', top_level_dir=str(TEST_DIR))
    cases = list(flatten(suite))
    tests_by_module = {}
    for case in cases:
        module = case.id().split('.', 1)[0]
        tests_by_module.setdefault(module, []).append(case)

    weights = {
        module: MODULE_SECONDS.get(module, 2.0 * len(module_cases))
        for module, module_cases in tests_by_module.items()
    }
    assignments = [[] for _ in range(SHARD_COUNT)]
    loads = [0.0] * SHARD_COUNT
    for module in sorted(tests_by_module, key=lambda name: (-weights[name], name)):
        shard = min(range(SHARD_COUNT), key=loads.__getitem__)
        assignments[shard].append(module)
        loads[shard] += weights[module]

    selected = set(assignments[args.shard - 1])
    shard_cases = [case for case in cases if case.id().split('.', 1)[0] in selected]
    print(f'Shard {args.shard}/{SHARD_COUNT}: {len(shard_cases)} tests, '
          f'{len(selected)} modules, estimated {loads[args.shard - 1]:.0f}s')
    result = unittest.TextTestRunner(verbosity=2).run(unittest.TestSuite(shard_cases))
    return 0 if result.wasSuccessful() else 1


if __name__ == '__main__':
    raise SystemExit(main())
