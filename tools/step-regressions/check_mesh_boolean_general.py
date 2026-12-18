"""Read each mesh Boolean export of the general-input cases with OpenCASCADE's
raw STEP builder at 1e-7 mm, healing off, and compare each volume with the
exact one Catallax wrote beside it.

Usage: `CATALLAX_MESH_PROOF=out cargo test --release -p catallax-features
--test mesh_boolean_general`, then `python check_mesh_boolean_general.py out`
with OCP 8.0.1.1 (`cadquery-ocp`).
"""
import sys
from pathlib import Path

from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.IFSelect import IFSelect_RetDone
from OCP.Interface import Interface_Static
from OCP.STEPControl import STEPControl_Reader
from OCP.StepData import StepData_Factors
from OCP.StepShape import StepShape_BrepWithVoids, StepShape_ManifoldSolidBrep
from OCP.StepToTopoDS import StepToTopoDS_Builder
from OCP.Transfer import Transfer_TransientProcess


def solids(path):
    reader = STEPControl_Reader()
    for key in ('read.stdsameparameter.mode', 'read.maxprecision.mode'):
        Interface_Static.SetIVal_s(key, 0)
    assert reader.ReadFile(str(path)) == IFSelect_RetDone, 'STEP read failed'
    model = reader.StepModel()
    found = [model.Value(i) for i in range(1, model.NbEntities() + 1)
             if isinstance(model.Value(i), (StepShape_ManifoldSolidBrep, StepShape_BrepWithVoids))]
    shapes = []
    for solid in found:
        process = Transfer_TransientProcess()
        process.SetModel(model)
        factors = StepData_Factors()
        factors.InitializeFactors(1., 1., 1.)
        builder = StepToTopoDS_Builder()
        builder.SetPrecision(1e-7)
        builder.SetMaxTol(1e-7)
        builder.Init(solid, process, factors)
        assert builder.IsDone(), 'raw solid translation failed'
        shapes.append(builder.Value())
    return shapes


def volume(shape):
    props = GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, props, 1e-9, False, False)
    return props.Mass()


def main(folder):
    folder = Path(folder)
    failures = 0
    paths = sorted(folder.glob('*.step'))
    assert paths, f'no STEP files in {folder}'
    for path in paths:
        exact = float(path.with_suffix('.volume').read_text())
        shapes = solids(path)
        valid = all(BRepCheck_Analyzer(s).IsValid() for s in shapes)
        total = sum(volume(s) for s in shapes)
        error = abs(total - exact) / exact
        ok = len(shapes) == 1 and valid and error <= 1e-12
        failures += not ok
        print(f'{path.stem}: {len(shapes)} solid, valid {valid}, volume {total:.9f}, '
              f'exact {exact:.9f}, relative error {error:.1e}{"" if ok else "  FAIL"}')
    sys.exit(1 if failures else 0)


if __name__ == '__main__':
    main(sys.argv[1])
