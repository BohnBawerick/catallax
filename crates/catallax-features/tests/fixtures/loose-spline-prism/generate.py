"""Makes prism.step, the fixture of tests/closed_profile_cuts.rs.

    python generate.py OUT            (needs cadquery-ocp 8)

A prism 8 mm high on one closed spline through five points, so that its side
is one face whose profile starts and ends in one place. One corner of the file
is then moved by 0.005 mm, as a careless writer leaves it.
"""
import re
import sys
from pathlib import Path

from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakeWire
from OCP.BRepPrimAPI import BRepPrimAPI_MakePrism
from OCP.GeomAPI import GeomAPI_PointsToBSpline
from OCP.IFSelect import IFSelect_RetDone
from OCP.STEPControl import STEPControl_AsIs, STEPControl_Writer
from OCP.TColgp import TColgp_Array1OfPnt
from OCP.gp import gp_Pnt, gp_Vec

OFF = 0.005


def prism():
    points = TColgp_Array1OfPnt(1, 6)
    for i, (x, y) in enumerate([(0, 0), (10, 0), (12, 6), (5, 10), (-2, 6), (0, 0)], 1):
        points.SetValue(i, gp_Pnt(x, y, 0))
    edge = BRepBuilderAPI_MakeEdge(GeomAPI_PointsToBSpline(points).Curve()).Edge()
    face = BRepBuilderAPI_MakeFace(BRepBuilderAPI_MakeWire(edge).Wire()).Face()
    return BRepPrimAPI_MakePrism(face, gp_Vec(0, 0, 8)).Shape()


def loosened(text):
    """The text with the middle one of its vertex points moved along x."""
    vertices = re.findall(r"#\d+\s*=\s*VERTEX_POINT\s*\(\s*''\s*,\s*#(\d+)\s*\)\s*;", text)
    point = vertices[len(vertices) // 2]
    found = re.search(r"#%s\s*=\s*CARTESIAN_POINT\s*\(\s*''\s*,\s*\(([^)]*)\)\s*\)\s*;" % point, text)
    values = [float(v) for v in found.group(1).split(",")]
    values[0] += OFF
    moved = ",".join("%.6f" % v for v in values)
    return text[:found.start(1)] + moved + text[found.end(1):]


out = Path(sys.argv[1]) / "prism.step"
writer = STEPControl_Writer()
writer.Transfer(prism(), STEPControl_AsIs)
assert writer.Write(str(out)) == IFSelect_RetDone
out.write_text(loosened(out.read_text()))
