"""A second fillet and a chamfer on a body with tolerant entities, read raw.

The Rust integration test builds each case as the application does: the owner's pocket with
its rim rolled at 1 mm, then the edit. It writes the body as numerical STEP,
and OpenCASCADE reads the file without TransferRoots, ShapeFix, sewing or
SameParameter. Each body has to be one valid solid. Volume checks use the
source volume adjusted by the edits. A strip along a straight edge is a
prism, and one round a circle is a section turned about the circle's axis.

The cases are those that build in
crates/catallax-features/tests/edge_edits_after_numerical_fillet.rs.
"""
import math
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

from OCP.BRepAlgoAPI import BRepAlgoAPI_Common
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox
from OCP.gp import gp_Pnt

from check_numerical_step import raw_solid, volume

ROOT = Path(__file__).resolve().parents[2]
STEP_DIR = 'CATALLAX_TOLERANT_EDGE_STEP_DIR'
# How far a volume may be from its reference, in cubic millimetres. The
# bodies' own tolerances are under 1e-5 mm on faces of a few hundred square
# millimetres.
VOLUME_MM3 = 1e-3

# The section a ball of radius 1 leaves between two faces at a right angle,
# and how far its centroid is from the edge along each face.
ROUND_AREA = 1 - math.pi / 4
ROUND_CENTROID = (5 / 6 - math.pi / 4) / ROUND_AREA

FLOOR_EDGE = 34
OUTER_EDGE = 76
BOSS_RADIUS = 3
BOSS = math.pi * BOSS_RADIUS ** 2 * 5


def round_along(radius, length):
    return ROUND_AREA * radius ** 2 * length


def slot(source):
    box = BRepPrimAPI_MakeBox(gp_Pnt(20, -53, 40), 6, 7, 30).Shape()
    common = BRepAlgoAPI_Common(source, box)
    assert common.IsDone(), 'OpenCASCADE built no common part'
    return volume(common.Shape())


# Each case's volume, less the rounded pocket's. The floor edge is concave, so
# its strip adds material. The outer edge is convex. The boss stands on the
# flat top, and the round at its foot is outside its wall.
CASES = {
    'second-fillet': lambda source: round_along(2, FLOOR_EDGE),
    'outer-fillet': lambda source: -round_along(3, OUTER_EDGE),
    'two-fillets': lambda source: round_along(2, FLOOR_EDGE) - round_along(2, OUTER_EDGE),
    'chamfer': lambda source: -0.5 * 2 * 2 * OUTER_EDGE,
    'uneven-chamfer': lambda source: 0.5 * 1.5 * 2.5 * FLOOR_EDGE,
    'fillet-chamfer-cut': lambda source: (round_along(2, FLOOR_EDGE) - 0.5 * 2 * 2 * OUTER_EDGE
                                          - slot(source)),
    # A pocket 20 by 12 by 10 in the flat top, and a bevel of 0.5 round its rim.
    'second-pocket-chamfer': lambda source: -(2400 + 8 + 0.5 / 3),
    'boss-foot-fillet': lambda source: BOSS + ROUND_AREA * math.tau * (BOSS_RADIUS + ROUND_CENTROID),
}


class TolerantEdgeEditTests(unittest.TestCase):
    def test_every_edge_edit_of_the_rounded_pocket_reads_raw_as_the_expected_solid(self):
        with tempfile.TemporaryDirectory(prefix='catallax-tolerant-edge-') as temporary:
            subprocess.run(
                ['cargo', 'test', '--locked', '--release', '-p', 'catallax-features',
                 '--test', 'edge_edits_after_numerical_fillet'],
                cwd=ROOT, env={**os.environ, STEP_DIR: temporary}, check=True,
            )
            self.check_solids(Path(temporary))

    def check_solids(self, directory):
        source = raw_solid(directory / 'rounded.step')
        self.assertTrue(BRepCheck_Analyzer(source).IsValid())
        for name in (*CASES, 'oblique-bevel-end', 'rounded-bevel-end', 'second-pocket-across',
                     'boss-wide-foot-fillet'):
            with self.subTest(case=name):
                solid = raw_solid(directory / f'{name}.step')
                self.assertTrue(BRepCheck_Analyzer(solid).IsValid())
                if name in CASES:
                    self.assertAlmostEqual(volume(solid), volume(source) + CASES[name](source),
                                           delta=VOLUME_MM3)


if __name__ == '__main__':
    unittest.main()
