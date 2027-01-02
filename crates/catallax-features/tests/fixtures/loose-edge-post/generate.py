"""Makes filed.step and turned.step, the fixtures of tests/loose_edges.rs.

    python generate.py OUT            (needs cadquery-ocp 8)


A plate with a D-shaped post (radius 10, flat at x = 5, top cut by the plane
x + z = 55, a slot at y = 4.5..6 that parts the top edge in two) and a wall at
x = 11..19 beside it. The longer edge between the post's round
face and its slanted top (an arc of an ellipse, faces 45 to 70 degrees apart) is
stored as a B-spline OFF mm to the side of the true curve in its middle, in the
plane of the top, with both ends on the true corners.
"""
import math, sys
from OCP.gp import gp_Pnt, gp_Dir, gp_Vec, gp_Ax1, gp_Ax2, gp_Pln, gp_Trsf, gp_Circ
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakePrism, BRepPrimAPI_MakeHalfSpace
from OCP.BRepBuilderAPI import (BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeWire,
    BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakePolygon, BRepBuilderAPI_Transform)
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRep import BRep_Builder, BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.GeomAbs import GeomAbs_Ellipse
from OCP.GeomAPI import GeomAPI_Interpolate, GeomAPI_ProjectPointOnCurve
from OCP.collections import HArray1_gp_Pnt, HArray1_double
from OCP.TopExp import TopExp_Explorer
from OCP.TopAbs import TopAbs_EDGE, TopAbs_SOLID
from OCP.TopoDS import TopoDS
from OCP.TopLoc import TopLoc_Location
from OCP.GProp import GProp_GProps
from OCP.BRepGProp import BRepGProp
from OCP.STEPControl import STEPControl_Writer, STEPControl_AsIs
from OCP.Interface import Interface_Static

OFF = 4.5e-5
R, FLAT, TOP = 10.0, 5.0, 55.0
TAN = math.tan(math.radians(3))

def post():
    half = math.acos(FLAT / R)
    circle = gp_Circ(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1), gp_Dir(1, 0, 0)), R)
    arc = BRepBuilderAPI_MakeEdge(circle, -half, half).Edge()
    y = R * math.sin(half)
    chord = BRepBuilderAPI_MakeEdge(gp_Pnt(FLAT, y, 0), gp_Pnt(FLAT, -y, 0)).Edge()
    face = BRepBuilderAPI_MakeFace(BRepBuilderAPI_MakeWire(arc, chord).Wire()).Face()
    prism = BRepPrimAPI_MakePrism(face, gp_Vec(0, 0, 70)).Shape()
    cut = BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(0, 0, TOP), gp_Dir(1, 0, 1)), -200, 200, -200, 200).Face()
    above = BRepPrimAPI_MakeHalfSpace(cut, gp_Pnt(0, 0, 200)).Solid()
    # A slot near one end parts the slanted edge in two, so that the curve of
    # the two faces goes on past the loose edge.
    slot = BRepPrimAPI_MakeBox(gp_Pnt(7.5, 4.5, 35), gp_Pnt(12, 6, 70)).Shape()
    return BRepAlgoAPI_Cut(BRepAlgoAPI_Cut(prism, above).Shape(), slot).Shape()

def wall(lean):
    # The face toward the post moves by "lean" at the wall's top, z = 30.
    p = BRepBuilderAPI_MakePolygon()
    for x, z in [(11, 0), (19, 0), (19, 30), (11 - lean, 30)]:
        p.Add(gp_Pnt(x, -12, z))
    p.Close()
    return BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(p.Wire()).Face(), gp_Vec(0, 24, 0)).Shape()

def body(lean):
    plate = BRepPrimAPI_MakeBox(gp_Pnt(0, -15, -5), gp_Pnt(25, 15, 0)).Shape()
    one = BRepAlgoAPI_Fuse(plate, post()).Shape()
    return BRepAlgoAPI_Fuse(one, wall(lean)).Shape()

def items(shape, kind):
    it = TopExp_Explorer(shape, kind)
    while it.More():
        yield it.Current()
        it.Next()

def volume(shape):
    props = GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, props, 1e-10)
    return props.Mass()

def loosen(shape):
    edges = [TopoDS.Edge(e) for e in items(shape, TopAbs_EDGE)]
    def span(e):
        c = BRepAdaptor_Curve(e)
        if c.GetType() != GeomAbs_Ellipse:
            return 0
        return c.LastParameter() - c.FirstParameter()
    edge = max(edges, key=span)
    print("ellipse spans", sorted(span(e) for e in edges if span(e)))
    c = BRepAdaptor_Curve(edge)
    first, last, n = c.FirstParameter(), c.LastParameter(), 60
    top = gp_Vec(1, 0, 1).Normalized()
    pts, pars = HArray1_gp_Pnt(1, n + 1), HArray1_double(1, n + 1)
    for i in range(n + 1):
        t = first + (last - first) * i / n
        p, d = gp_Pnt(), gp_Vec()
        c.D1(t, p, d)
        # Outward from the top face: the true curve then lies inside that face.
        side = d.Crossed(top).Normalized()
        pts.SetValue(i + 1, p.Translated(side.Multiplied(OFF * math.sin(math.pi * i / n))))
        pars.SetValue(i + 1, t)
    fit = GeomAPI_Interpolate(pts, pars, False, 1e-12)
    fit.Perform()
    b = BRep_Builder()
    b.UpdateEdge(edge, fit.Curve(), TopLoc_Location(), 6e-5)
    b.Range(edge, first, last, True)
    mid = 0.5 * (first + last)
    q = fit.Curve().Value(mid)
    x, y, z = q.X(), q.Y(), q.Z()
    print("middle off the cylinder %.3g, off the plane %.3g" % (abs(math.hypot(x, y) - R), abs(x + z - TOP) / math.sqrt(2)))

def turned(shape):
    z, x = gp_Trsf(), gp_Trsf()
    z.SetRotation(gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), math.radians(17))
    x.SetRotation(gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(1, 0, 0)), math.radians(23))
    return BRepBuilderAPI_Transform(shape, x.Multiplied(z), True).Shape(), x.Multiplied(z)

def write(shape, path):
    assert BRepCheck_Analyzer(shape).IsValid(), path
    w = STEPControl_Writer()
    Interface_Static.SetIVal_s("write.surfacecurve.mode", 0)
    w.Transfer(shape, STEPControl_AsIs)
    w.Write(path)

out = sys.argv[1]
shape = body(0.0)
loosen(shape)
write(shape, out + "/filed.step")
other, trsf = turned(shape)
write(other, out + "/turned.step")
done = body(30 * TAN)
print("solids", len(list(items(done, TopAbs_SOLID))), "volume before %.9f after %.9f" % (volume(body(0.0)), volume(done)))
for name, p in [("face", gp_Pnt(11, 0, 15)), ("neutral", gp_Pnt(11, 0, 0))]:
    print(name, p.Transformed(trsf).Coord())
print("pull", gp_Dir(0, 0, 1).Transformed(trsf).Coord())
