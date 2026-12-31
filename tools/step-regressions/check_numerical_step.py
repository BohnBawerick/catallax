"""Reads one solid of a STEP file with OpenCASCADE, without healing.

Uses the repository's supported raw StepToTopoDS builder, never TransferRoots,
ShapeFix, sewing or SameParameter.
"""
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.gp import gp_Pnt
from OCP.TopAbs import (TopAbs_EDGE, TopAbs_FACE, TopAbs_IN, TopAbs_ON,
                        TopAbs_OUT, TopAbs_SOLID, TopAbs_VERTEX, TopAbs_WIRE)
from test_loopless_faces import unique
from OCP.IFSelect import IFSelect_RetDone
from OCP.Interface import Interface_Static
from OCP.STEPControl import STEPControl_Reader
from OCP.StepData import StepData_Factors
from OCP.StepShape import StepShape_ManifoldSolidBrep
from OCP.StepToTopoDS import StepToTopoDS_Builder
from OCP.Transfer import Transfer_TransientProcess


def raw_solid(path):
    """Same raw builder as test_loopless_faces, using OCP 7.8's required factors."""
    reader = STEPControl_Reader()
    settings = {'read.stdsameparameter.mode': 0, 'read.maxprecision.mode': 0}
    previous = {key: Interface_Static.IVal_s(key) for key in settings}
    try:
        for key, value in settings.items():
            assert Interface_Static.SetIVal_s(key, value), key
        assert reader.ReadFile(str(path)) == IFSelect_RetDone, 'STEP read failed'
        model = reader.StepModel()
        solids = [model.Value(i) for i in range(1, model.NbEntities() + 1)
                  if isinstance(model.Value(i), StepShape_ManifoldSolidBrep)]
        assert len(solids) == 1, 'expected one explicit STEP solid'
        process = Transfer_TransientProcess()
        process.SetModel(model)
        # These files explicitly use millimetres and radians. No scaling or
        # precision/healing policy is inferred from numerical source tolerance.
        factors = StepData_Factors()
        factors.InitializeFactors(1., 1., 1.)
        builder = StepToTopoDS_Builder()
        builder.SetPrecision(1e-7)
        builder.SetMaxTol(1e-7)
        builder.Init(solids[0], process, factors)
        assert builder.IsDone(), 'raw solid translation failed'
        return builder.Value()
    finally:
        for key, value in previous.items():
            Interface_Static.SetIVal_s(key, value)


def volume(shape):
    # Without an accuracy OpenCASCADE is off by 0.78 mm3 on a part of 318,000 mm3 with splines.
    props = GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, props, 1e-9, False)
    return props.Mass()


def topology(shape):
    faces = unique(shape, TopAbs_FACE)
    wires = [len(unique(face, TopAbs_WIRE)) for face in faces]
    vertices = len(unique(shape, TopAbs_VERTEX))
    edges = len(unique(shape, TopAbs_EDGE))
    return {'solids': len(unique(shape, TopAbs_SOLID)), 'faces': len(faces),
            'edges': edges, 'vertices': vertices, 'two_loop_faces': wires.count(2),
            'euler_with_face_holes': vertices - edges + sum(2 - n for n in wires)}


def state(shape, point):
    result = BRepClass3d_SolidClassifier(shape, gp_Pnt(*point), 1e-7).State()
    return {TopAbs_IN: 'inside', TopAbs_OUT: 'outside', TopAbs_ON: 'boundary'}.get(result, 'unknown')
