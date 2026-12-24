#!/usr/bin/env python3
"""Audit raw replay STEP solids and measure the part a STEP file holds."""
import contextlib
import json
import math
import os
from pathlib import Path
import sys

from OCP.Bnd import Bnd_Box
from OCP.BRepBndLib import BRepBndLib
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.IFSelect import IFSelect_RetDone
from OCP.Interface import Interface_Static
from OCP.STEPControl import STEPControl_Reader
from OCP.StepShape import StepShape_BrepWithVoids, StepShape_ManifoldSolidBrep
from OCP.StepToTopoDS import StepToTopoDS_Builder
from OCP.TopAbs import TopAbs_FACE
from OCP.TopExp import TopExp_Explorer
from OCP.Transfer import Transfer_TransientProcess

from checks import RAW_POLICY, ROOT, raw_step_errors, read, sha, indexed_replay_cases


def raw_shapes(path):
    reader = STEPControl_Reader()
    settings = {'read.stdsameparameter.mode': 0, 'read.maxprecision.mode': 0}
    previous = {name: Interface_Static.IVal_s(name) for name in settings}
    try:
        for name, value in settings.items():
            if not Interface_Static.SetIVal_s(name, value):
                return []
        if reader.ReadFile(str(path)) != IFSelect_RetDone:
            return []
        model = reader.StepModel()
        solids = [model.Value(i) for i in range(1, model.NbEntities() + 1)
                  if isinstance(model.Value(i), StepShape_ManifoldSolidBrep)]
        shapes = []
        for solid in solids:
            process = Transfer_TransientProcess()
            process.SetModel(model)
            builder = StepToTopoDS_Builder()
            builder.SetPrecision(1e-7)
            builder.SetMaxTol(1e-7)
            if isinstance(solid, StepShape_BrepWithVoids):
                builder.Init(theBRepWithVoids=solid, theTP=process)
            else:
                builder.Init(solid, process)
            if not builder.IsDone():
                return []
            shapes.append(builder.Value())
        return shapes
    finally:
        for name, value in previous.items():
            Interface_Static.SetIVal_s(name, value)


def valid(path):
    shapes = raw_shapes(path)
    return bool(shapes) and all(BRepCheck_Analyzer(shape).IsValid() for shape in shapes)


def solid_properties(shape):
    """Converged volume of one solid, its spread, and its moments."""
    # Use the cheap sequence only when it converges. A fine pass must use its
    # own spread, not inherit a wider margin from an unconverged coarse pass.
    for epsilons in ((1e-6, 1e-7, 1e-8), (1e-10, 1e-12, 1e-14)):
        values = []
        for epsilon in epsilons:
            properties = GProp_GProps()
            error = BRepGProp.VolumePropertiesGK_s(shape, properties, epsilon, True, False, False, False, False)
            if error < 0 or not math.isfinite(properties.Mass()):
                return None
            values.append(properties.Mass())
        if abs(values[-1] - values[-2]) <= max(1, abs(values[-1])) * 1e-10:
            break
    else:
        return None
    # The adaptive pass above takes minutes when it also carries the moments.
    moments = GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, moments, 1e-10, True, False)
    values.append(moments.Mass())
    return values[-2], max(values) - min(values), moments


def measure(path, deviation):
    """The part one STEP file holds, read without healing.

    Each quantity is an interval wide enough for a surface `deviation` mm away
    from the written one, so two files of one part, or a file and the numbers
    stated for it, must overlap. A shell of thickness d and area A holds A*d,
    which bounds the change of the volume and, times a lever arm within the
    part, of its moments. The area of a face shifted by d changes by d times
    its integrated curvature, and that is at most the turning along its edges.
    """
    shapes = raw_shapes(path)
    if not shapes or not all(BRepCheck_Analyzer(shape).IsValid() for shape in shapes):
        return {'valid': False}
    total, surface, box = GProp_GProps(), GProp_GProps(), Bnd_Box()
    volume, spread, length, faces = 0.0, 0.0, 0.0, 0
    for shape in shapes:
        measured = solid_properties(shape)
        if measured is None:
            return {'valid': False}
        volume += measured[0]
        spread += measured[1]
        total.Add(measured[2])
        area = GProp_GProps()
        BRepGProp.SurfaceProperties_s(shape, area, 1e-12, False)
        surface.Add(area)
        BRepBndLib.AddOptimal_s(shape, box, False, False)
        lines = GProp_GProps()
        BRepGProp.LinearProperties_s(shape, lines)
        length += lines.Mass()
        explorer = TopExp_Explorer(shape, TopAbs_FACE)
        while explorer.More():
            faces += 1
            explorer.Next()
    deviation = max(deviation, 1e-7)
    corners = [get() for corner in (box.CornerMin(), box.CornerMax())
               for get in (corner.X, corner.Y, corner.Z)]
    reach = math.dist(corners[:3], corners[3:])
    area = surface.Mass()
    shell = area * deviation + spread
    centre, matrix = total.CentreOfMass(), total.MatrixOfInertia()

    def about(value, margin):
        return {'lo': value - margin, 'hi': value + margin}

    arm = 2 * shell * reach / abs(volume) + 1e-9 * reach
    moment = 2 * shell * reach ** 2 + 1e-9 * abs(volume) * reach ** 2
    return {'valid': True, 'solids': len(shapes), 'faces': faces,
            'volume': about(volume, shell),
            'area': about(area, 2 * math.pi * length * deviation + 1e-6 * area),
            'centroid': [about(value, arm) for value in (centre.X(), centre.Y(), centre.Z())],
            'inertia': [[about(matrix.Value(r, c), moment) for c in (1, 2, 3)] for r in (1, 2, 3)],
            'bounding_box': [about(value, deviation + 1e-6 * reach) for value in corners]}


@contextlib.contextmanager
def quiet():
    """OpenCASCADE prints entity diagnostics through native stdout and stderr.
    Keep them off public logs, with any path or geometry of the private corpus."""
    saved = [os.dup(fd) for fd in (1, 2)]
    try:
        with open(os.devnull, 'w') as sink:
            for fd in (1, 2):
                os.dup2(sink.fileno(), fd)
            yield
    finally:
        for fd, original in zip((1, 2), saved):
            os.dup2(original, fd)
            os.close(original)


def main(report):
    replay = json.loads(Path(report).read_text())
    policy = read(ROOT / RAW_POLICY)
    observations, checked = [], 0
    with quiet():
        for index, case in indexed_replay_cases(replay):
            path = Path(case['path']) / 'answer.step'
            if path.exists():
                checked += 1
                try:
                    passed = valid(path)
                except Exception:
                    passed = False
                observations.append({'index': index, 'step_sha256': sha(path), 'valid': passed})
            else:
                observations.append({'index': index, 'step_sha256': None, 'valid': None})
    errors = raw_step_errors(observations, policy)
    print(json.dumps({'raw_step_checked': checked,
                      'raw_step_invalid': [row['index'] for row in observations if row['valid'] is False],
                      'known_raw_invalid': policy['known_raw_invalid'],
                      'raw_step_failures': errors}))
    return bool(errors)


def measure_all(items):
    """A file that breaks the reader holds no valid part."""
    found = []
    with quiet():
        for path, deviation in items:
            try:
                found.append(measure(path, deviation))
            except Exception:
                found.append({'valid': False})
    return found


if __name__ == '__main__':
    # --measure is how grade.py compares the STEP files of two answers.
    if sys.argv[1:] == ['--measure']:
        print(json.dumps(measure_all(json.load(sys.stdin))))
        sys.exit()
    sys.exit(main(sys.argv[-1]))
