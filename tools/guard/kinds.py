#!/usr/bin/env python3
"""The kinds of faces and contacts in STEP files, one line a file.

    python kinds.py FILE...            (needs cadquery-ocp 8.0.1.1)

A kind is a pair of surface types meeting at an edge, smoothly or at an angle;
a seam or a pole on a surface type; a face with a hole in it; several solids;
or a void. A part earns its place in the list by a kind no listed part has.
"""
import json
import math
import sys

from OCP.BRep import BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Surface
from OCP.GeomAPI import GeomAPI_ProjectPointOnSurf
from OCP.GeomLProp import GeomLProp_SLProps
from OCP.STEPControl import STEPControl_Reader
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_SHELL, TopAbs_SOLID, TopAbs_WIRE
from OCP.TopExp import TopExp, TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.OCP.collections import IndexedDataMap_TopoDS_Shape_List_TopoDS_Shape_TopTools_ShapeMapHasher as Uses

as_edge = getattr(TopoDS, 'Edge_s', None) or TopoDS.Edge
as_face = getattr(TopoDS, 'Face_s', None) or TopoDS.Face


def walk(shape, kind):
    found = TopExp_Explorer(shape, kind)
    while found.More():
        yield found.Current()
        found.Next()


def surface(face):
    return str(BRepAdaptor_Surface(face).GetType()).split('GeomAbs_')[-1].replace('Surface', '').lower()


def normal(face, point):
    held = BRep_Tool.Surface_s(face)
    at = GeomAPI_ProjectPointOnSurf(point, held)
    if at.NbPoints() < 1:
        return None
    u, v = at.LowerDistanceParameters()
    found = GeomLProp_SLProps(held, u, v, 1, 1e-9)
    if not found.IsNormalDefined():
        return None
    n = found.Normal()
    return (n.X(), n.Y(), n.Z())


def kinds(path):
    reader = STEPControl_Reader()
    reader.ReadFile(str(path))
    reader.TransferRoots()
    shape = reader.OneShape()
    found = set()
    solids = sum(1 for _ in walk(shape, TopAbs_SOLID))
    if solids > 1:
        found.add('solids')
    if sum(1 for _ in walk(shape, TopAbs_SHELL)) > solids:
        found.add('void-or-sheet')
    for face in walk(shape, TopAbs_FACE):
        face = as_face(face)
        kind = surface(face)
        found.add(kind)
        if sum(1 for _ in walk(face, TopAbs_WIRE)) > 1:
            found.add(f'hole-in-{kind}')
        for edge in walk(face, TopAbs_EDGE):
            edge = as_edge(edge)
            if BRep_Tool.Degenerated_s(edge):
                found.add(f'pole-on-{kind}')
            elif BRep_Tool.IsClosed_s(edge, face):
                found.add(f'seam-on-{kind}')
    uses = Uses()
    TopExp.MapShapesAndAncestors_s(shape, TopAbs_EDGE, TopAbs_FACE, uses)
    for i in range(1, uses.Size() + 1):
        edge = as_edge(uses.FindKey(i))
        faces = [as_face(f) for f in uses.FindFromIndex(i)]
        if BRep_Tool.Degenerated_s(edge) or len(faces) != 2 or faces[0].IsSame(faces[1]):
            continue
        curve = BRepAdaptor_Curve(edge)
        point = curve.Value((curve.FirstParameter() + curve.LastParameter()) / 2)
        first, second = (normal(f, point) for f in faces)
        if first is None or second is None:
            continue
        smooth = abs(sum(a * b for a, b in zip(first, second))) > math.cos(math.radians(2))
        pair = '+'.join(sorted(surface(f) for f in faces))
        found.add(f'{pair}-{"smooth" if smooth else "sharp"}')
    return sorted(found)


if __name__ == '__main__':
    for path in sys.argv[1:]:
        try:
            print(json.dumps({'file': path, 'kinds': kinds(path)}), flush=True)
        except Exception as error:
            print(json.dumps({'file': path, 'error': str(error)[:200]}), flush=True)
