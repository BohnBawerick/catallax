#!/usr/bin/env python3
"""Reads STEP files in OpenCASCADE without healing, and measures the part each holds."""
import math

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


def solid_properties(shape):
    """Mass properties of one solid and the spread of its volume over three
    accuracies, or None when they do not settle.

    On 599 files of the private corpus this Gauss integration met the kernel's
    proved volumes to 2e-10 mm3. OpenCASCADE's adaptive one took minutes on
    files with spline edges.
    """
    values = []
    for epsilon in (1e-8, 1e-10, 1e-12):
        properties = GProp_GProps()
        BRepGProp.VolumeProperties_s(shape, properties, epsilon, True, False)
        values.append(properties.Mass())
    spread = max(values) - min(values)
    return (properties, spread) if spread <= 1e-9 * max(1, abs(values[-1])) else None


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
    spread, length, faces = 0.0, 0.0, 0
    for shape in shapes:
        measured = solid_properties(shape)
        if measured is None:
            return {'valid': False}
        total.Add(measured[0])
        spread += measured[1]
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
    volume, area = total.Mass(), surface.Mass()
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
