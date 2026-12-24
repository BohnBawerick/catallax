#!/usr/bin/env python3
"""Audit raw replay STEP solids and the standard reader for affine UV changes."""
from fractions import Fraction
import json
import math
import os
from pathlib import Path
import sys

from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.IFSelect import IFSelect_RetDone
from OCP.Interface import Interface_Static
from OCP.STEPControl import STEPControl_Reader
from OCP.StepShape import StepShape_BrepWithVoids, StepShape_ManifoldSolidBrep
from OCP.StepToTopoDS import StepToTopoDS_Builder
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


def properties_valid(path, manifest):
    """The changed answer's STEP file holds the shape and volume it claims.

    Every raw solid is valid and their measured volume lies inside the stated
    enclosure. An answer called exact states at most 1e-7 mm of deviation; an
    approximate one is measured at the deviation it states.
    """
    bound = Fraction(manifest['step']['max_deviation'])
    # A bound is a distance: a negative declaration proves nothing at all.
    if bound < 0 or (manifest.get('exact') is not False and bound > Fraction(1, 10_000_000)):
        return False
    shapes = raw_shapes(path)
    if not shapes or not all(BRepCheck_Analyzer(shape).IsValid() for shape in shapes):
        return False
    total, margin = 0.0, 0.0
    for shape in shapes:
        measured = solid_volume(shape, max(float(bound), 1e-7))
        if measured is None:
            return False
        total += measured[0]
        margin += measured[1]
    interval = manifest['properties']['volume']
    return (math.isfinite(margin) and margin >= 0
            and float(Fraction(interval['lo'])) - margin <= total <= float(Fraction(interval['hi'])) + margin)


def audit_changed(report, policy):
    """Measure the STEP file of every case whose recorded answer moved."""
    changed = set(report.get('changed_indices', []))
    listed = set(policy.get('known_raw_invalid', []))
    approved = {row['index']: row['step_sha256']
                for ruling in policy.get('rulings', []) for row in ruling['approved']}
    results = []
    for index, case in indexed_replay_cases(report):
        path = Path(case['path']) / 'answer.step'
        if index not in changed or not path.exists():
            continue
        # A ruled raw-invalid file that did not change stays under its ruling.
        if index in listed and sha(path) == approved.get(index):
            continue
        try:
            passed = properties_valid(path, case['response']['manifest'])
        except Exception:
            passed = False
        results.append({'index': index, 'passed': passed})
    return results


def solid_volume(shape, deviation=1e-7):
    """Converged volume and its margin (area x deviation plus integration spread)."""
    # Use the cheap sequence only when it converges. A fine pass must use its
    # own spread, not inherit a wider margin from an unconverged coarse pass.
    for epsilons in ((1e-6, 1e-7, 1e-8), (1e-10, 1e-12, 1e-14)):
        values = []
        for epsilon in epsilons:
            properties = GProp_GProps()
            error = BRepGProp.VolumePropertiesGK_s(
                shape, properties, epsilon, True, False, False, False, False)
            if error < 0 or not math.isfinite(properties.Mass()):
                return None
            values.append(properties.Mass())
        if abs(values[-1] - values[-2]) <= max(1, abs(values[-1])) * 1e-10:
            break
    else:
        return None
    area = GProp_GProps()
    BRepGProp.SurfaceProperties_s(shape, area, 1e-12, False)
    spread = max(values) - min(values)
    return values[-1], area.Mass() * deviation + spread


def main(report, changed_only=False):
    replay = json.loads(Path(report).read_text())
    policy = read(ROOT / RAW_POLICY)
    observations, checked, audited = [], 0, []
    # OCCT can print entity diagnostics through native stdout/stderr. Keep them
    # off public logs, including paths and geometry from the private corpus.
    saved = [os.dup(fd) for fd in (1, 2)]
    try:
        with open(os.devnull, 'w') as sink:
            for fd in (1, 2):
                os.dup2(sink.fileno(), fd)
            audited = audit_changed(replay, policy)
            for index, case in [] if changed_only else indexed_replay_cases(replay):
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
    finally:
        for fd, original in zip((1, 2), saved):
            os.dup2(original, fd)
            os.close(original)
    errors = [] if changed_only else raw_step_errors(observations, policy)
    errors += [f"index {row['index']}: wrong shape or volume in the changed STEP file"
               for row in audited if not row['passed']]
    print(json.dumps({'raw_step_checked': checked,
                      'raw_step_invalid': [row['index'] for row in observations if row['valid'] is False],
                      'known_raw_invalid': policy['known_raw_invalid'],
                      'changed_audit': audited,
                      'raw_step_failures': errors}))
    return bool(errors)


if __name__ == '__main__':
    # --changed measures only the changed cases, for corpora the raw-invalid
    # rulings do not index (the rebuild corpus). --valid checks one STEP file.
    if '--valid' in sys.argv[1:-1]:
        sys.exit(not valid(Path(sys.argv[-1])))
    sys.exit(main(sys.argv[-1], changed_only='--changed' in sys.argv[1:-1]))
