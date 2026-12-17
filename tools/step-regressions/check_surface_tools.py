"""Read each P19 example export with OpenCASCADE's raw STEP builder at
1e-7 mm, check every solid, and compare volumes with independent values."""
import math
import sys
from pathlib import Path

from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.IFSelect import IFSelect_RetDone
from OCP.Interface import Interface_Static
from OCP.STEPControl import STEPControl_Reader
from OCP.StepData import StepData_Factors
from OCP.StepShape import StepShape_ManifoldSolidBrep, StepShape_BrepWithVoids
from OCP.StepToTopoDS import StepToTopoDS_Builder
from OCP.Transfer import Transfer_TransientProcess
from OCP.TopAbs import TopAbs_FACE
from OCP.TopExp import TopExp_Explorer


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


def faces(shape):
    count = 0
    explorer = TopExp_Explorer(shape, TopAbs_FACE)
    while explorer.More():
        count += 1
        explorer.Next()
    return count


def fillet_ring(R, h, r):
    """Cylinder radius R, height h, its top rim rounded with radius r."""
    area = r * r * (1 - math.pi / 4)
    moment = r * r * (R - r / 2) - (math.pi * r * r / 4) * (R - r + 4 * r / (3 * math.pi))
    return math.pi * R * R * h - 2 * math.pi * moment


def rounded_block():
    """40 x 20 x 20 block with one 40 mm top edge rounded with radius 6."""
    return 40 * 20 * 20 - 40 * (36 - 9 * math.pi)


EXPECTED = {
    'a1': 4000.0, 'a2': 4000.0, 'a3': 4000.0,
    'b1': 4000 * math.pi, 'b2': rounded_block(), 'b3': 2000 * math.pi / 3,
    'b4': fillet_ring(10, 10, 3),
}
SUMS = {('c1-above', 'c1-below'): 4000.0, ('c2-above', 'c2-below'): 4000.0,
        ('c3-above', 'c3-below'): 1000 * math.pi, ('c4-above', 'c4-below2'): 8000.0}


def main(folder):
    folder = Path(folder)
    volumes = {}
    ok = True
    for path in sorted(folder.glob('*.step')):
        try:
            shapes = solids(path)
            valid = all(BRepCheck_Analyzer(shape).IsValid() for shape in shapes)
            total = sum(volume(shape) for shape in shapes)
            count = sum(faces(shape) for shape in shapes)
            volumes[path.stem] = total
            print(f'{path.stem}: solids {len(shapes)} faces {count} valid {valid} volume {total:.9f}')
            ok &= valid and len(shapes) > 0
        except AssertionError as error:
            print(f'{path.stem}: FAILED {error}')
            ok = False
    for name, want in EXPECTED.items():
        if name in volumes:
            error = abs(volumes[name] - want) / want
            print(f'{name}: volume {volumes[name]:.9f} expected {want:.9f} relative error {error:.2e}')
            ok &= error < 1e-6
    if 'b5' in volumes and 'b5-target' in volumes:
        error = abs(volumes['b5'] - volumes['b5-target']) / volumes['b5-target']
        print(f'b5: volume {volumes["b5"]:.9f} target {volumes["b5-target"]:.9f} relative error {error:.2e}')
        ok &= error < 1e-6
    for (a, b), want in SUMS.items():
        if a in volumes and b in volumes:
            total = volumes[a] + volumes[b]
            error = abs(total - want) / want
            print(f'{a} + {b}: {total:.9f} expected {want:.9f} relative error {error:.2e}')
            ok &= error < 1e-6
    print('ALL OK' if ok else 'SOME FAILED')


if __name__ == '__main__':
    main(sys.argv[1])
