"""Read the bodies of a Boolean with a tolerant body raw with OpenCASCADE.

The Rust test `boolean_after_numerical_fillet` writes the rounded pocket and
selected edits as STEP when `CATALLAX_TOLERANT_BOOLEAN_STEP_DIR` names a
directory. This script reads the pocket and the edits listed in `CASES` with the
healing-off StepToTopoDS helper (no TransferRoots, ShapeFix, sewing or
SameParameter), asks OpenCASCADE's checker whether the solid is valid, and
holds its volume against the rounded pocket's, less or plus what OpenCASCADE
finds the tool and the rounded pocket have in common.

The reference is built from the common part, not from OpenCASCADE's cut or
fuse of the two: on the sliver case its cut removes 0.4956 mm3 where its own
common part is 0.4094 mm3, and Catallax removes 0.4096 mm3.

    CATALLAX_TOLERANT_BOOLEAN_STEP_DIR=DIR cargo test --release \\
        -p catallax-features --test boolean_after_numerical_fillet
    python3 -B tools/step-regressions/check_tolerant_boolean.py DIR
"""
import json
import math
import sys
from pathlib import Path

from OCP.BRepAlgoAPI import BRepAlgoAPI_Common
from OCP.BRepBuilderAPI import BRepBuilderAPI_Transform
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCylinder
from OCP.gp import gp_Ax1, gp_Ax2, gp_Dir, gp_Pnt, gp_Quaternion, gp_Trsf, gp_Vec

from check_numerical_step import raw_solid, topology, volume

# How far a volume may be from the reference, in cubic millimetres. The
# bodies' own tolerances are under 1e-5 mm on faces of a few hundred square
# millimetres, and OpenCASCADE's common part is built to its own 1e-7 mm.
VOLUME_MM3 = 1e-3


def placed(shape, corner, rotation=(1.0, 0.0, 0.0, 0.0)):
    w, x, y, z = rotation
    length = math.sqrt(w * w + x * x + y * y + z * z)
    move = gp_Trsf()
    move.SetRotation(gp_Quaternion(x / length, y / length, z / length, w / length))
    move.SetTranslationPart(gp_Vec(*corner))
    return BRepBuilderAPI_Transform(shape, move, True).Shape()


def box(corner, size, rotation=(1.0, 0.0, 0.0, 0.0)):
    return placed(BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), *size).Shape(), corner, rotation)


def cylinder(base, radius, height):
    axis = gp_Ax2(gp_Pnt(*base), gp_Dir(0, 0, 1))
    return BRepPrimAPI_MakeCylinder(axis, radius, height).Shape()


def turned(shape, point, direction, degrees):
    move = gp_Trsf()
    move.SetRotation(gp_Ax1(gp_Pnt(*point), gp_Dir(*direction)), math.radians(degrees))
    return BRepBuilderAPI_Transform(shape, move, True).Shape()


SLOT = ((20, -53, 40), (6, 7, 30))
NARROW = box((18, -53, 55), (3, 7, 8))
# Each case: the file's name, 'cut' or 'fuse', and the tool's shapes. They
# are the tools of crates/catallax-features/tests/boolean_after_numerical_fillet.rs.
CASES = [
    ('cut', 'cut', [box(*SLOT)]),
    ('boss', 'fuse', [box((-8, -45, 55), (12, 5, 8))]),
    ('standing-boss', 'fuse', [box((-12, -70, 60), (6, 10, 6))]),
    ('flush-cut', 'cut', [box((-12, -70, 54), (6, 10, 6))]),
    ('round-boss', 'fuse', [cylinder((-9.001, -65.002, 60), 3.0001, 5)]),
    ('close-flush-pattern', 'cut', [box((x, -70, 54), (2, 10, 6))
                                    for x in (-12, -9.995, -7.99)]),
    ('narrow-cut', 'cut', [box((-12, -70, 54), (0.0002, 10, 12))]),
    ('linear-pattern', 'cut', [box(*SLOT), box((10, -53, 40), (6, 7, 30))]),
    ('circular-pattern', 'cut', [NARROW, turned(NARROW, (15, 0, 35), (0, 1, 0), 15)]),
    ('sliver', 'cut', [box((18.035857804, -51.915919192, 62.396912170), (12, 8, 3),
                           (0.912267237, -0.387554629, 0.132551490, 0.0))]),
]


def main(directory):
    rounded = raw_solid(directory / 'rounded.step')
    assert BRepCheck_Analyzer(rounded).IsValid(), 'the rounded pocket is not a valid solid'
    rows = [{'case': 'rounded', 'valid': True, 'volume_mm3': volume(rounded),
             'topology': topology(rounded)}]
    for name, operation, tools in CASES:
        shape = raw_solid(directory / f'{name}.step')
        reference = volume(rounded)
        for tool in tools:
            builder = BRepAlgoAPI_Common(rounded, tool)
            assert builder.IsDone(), f'{name}: OpenCASCADE built no common part'
            common = volume(builder.Shape())
            reference += volume(tool) - common if operation == 'fuse' else -common
        rows.append({'case': name, 'valid': BRepCheck_Analyzer(shape).IsValid(),
                     'volume_mm3': volume(shape), 'reference_mm3': reference,
                     'gap_mm3': volume(shape) - reference, 'topology': topology(shape)})
    for row in rows:
        print(json.dumps(row))
    for row in rows[1:]:
        assert row['valid'], f"{row['case']}: OpenCASCADE reads an invalid solid"
        assert abs(row['gap_mm3']) <= VOLUME_MM3, (
            f"{row['case']}: volume is {row['gap_mm3']} mm3 from the reference")


if __name__ == '__main__':
    main(Path(sys.argv[1]))
