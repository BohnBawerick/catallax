#!/usr/bin/env python3
"""Writes the made parts of the guard's full run, and one source line for each.

    python make_parts.py OUT            (needs cadquery-ocp 8.0.1.1)

OUT gets the STEP files and made.jsonl. The families:

  walls  17 parts of the kinds a hollow meets
  pole   balls, cones and domes cut through, or beside, a point where a
         surface's own coordinates close, also turned and scaled
  cut    66 Booleans with balls, plain and as splines, and a dented spline
         plate as tool and as part
  e      spline ellipsoids and spheroids as cutting tools, volumes by formula
  crease a grooved bar whose side is one surface with corners, volume by formula
  axis   a tube and a bored cone turned in space and cut by a plane that holds
         their axis to the last digits only, volumes by formula
  touch  a turned plate whose bore just touches the floor of its pocket, with axes
         of five digits, and two cones base to base with their corners moved by
         0.000003 mm, volumes by formula
"""
from fractions import Fraction
import hashlib
import json
import math
import os
from pathlib import Path
import random
import re
import sys

from OCP.BRep import BRep_Builder
from OCP.BRepLib import BRepLib
from OCP.TopoDS import TopoDS_Shell
from OCP.BRepAlgoAPI import BRepAlgoAPI_Common, BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCP.BRepBuilderAPI import (BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakeWire,
                                BRepBuilderAPI_NurbsConvert, BRepBuilderAPI_Sewing, BRepBuilderAPI_Transform,
                                BRepBuilderAPI_MakeSolid, BRepBuilderAPI_GTransform)
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepFilletAPI import BRepFilletAPI_MakeChamfer, BRepFilletAPI_MakeFillet
from OCP.BRepGProp import BRepGProp
from OCP.BRepOffsetAPI import BRepOffsetAPI_ThruSections
from OCP.BRepPrimAPI import (BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCone, BRepPrimAPI_MakeCylinder,
                             BRepPrimAPI_MakeHalfSpace, BRepPrimAPI_MakePrism, BRepPrimAPI_MakeRevol,
                             BRepPrimAPI_MakeSphere)
from OCP.Geom import Geom_BSplineCurve, Geom_BSplineSurface
from OCP.GeomAPI import GeomAPI_Interpolate, GeomAPI_PointsToBSpline
from OCP.GProp import GProp_GProps
from OCP.Message import Message, Message_Printer
from OCP.OCP.collections import (Array1_double, Array1_gp_Pnt, Array1_int, Array2_gp_Pnt, HArray1_gp_Pnt)
from OCP.STEPControl import STEPControl_AsIs, STEPControl_Writer
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_SHELL
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Ax1, gp_Ax2, gp_Dir, gp_Elips, gp_GTrsf, gp_Pln, gp_Pnt, gp_Quaternion, gp_Trsf, gp_Vec, gp_XYZ
from OCP.BRepAdaptor import BRepAdaptor_Curve

P = gp_Pnt
O, Z = P(0, 0, 0), gp_Dir(0, 0, 1)
as_edge = getattr(TopoDS, 'Edge_s', None) or TopoDS.Edge
as_face = getattr(TopoDS, 'Face_s', None) or TopoDS.Face
as_shell = getattr(TopoDS, 'Shell_s', None) or TopoDS.Shell


def box(at, size):
    return BRepPrimAPI_MakeBox(P(*at), *size).Shape()


def cylinder(at, r, h):
    return BRepPrimAPI_MakeCylinder(gp_Ax2(P(*at), Z), r, h).Shape()


def cone(at, r0, r1, h):
    return BRepPrimAPI_MakeCone(gp_Ax2(P(*at), Z), r0, r1, h).Shape()


def ball(r, at=(0, 0, 0)):
    return BRepPrimAPI_MakeSphere(P(*at), r).Shape()


def fuse(a, b):
    return BRepAlgoAPI_Fuse(a, b).Shape()


def cut(a, b):
    return BRepAlgoAPI_Cut(a, b).Shape()


def spline_form(shape):
    return BRepBuilderAPI_NurbsConvert(shape, True).Shape()


def line(a, b):
    return BRepBuilderAPI_MakeEdge(P(*a), P(*b)).Edge()


def wire(*edges):
    made = BRepBuilderAPI_MakeWire()
    for edge in edges:
        made.Add(edge)
    return made.Wire()


def through(points, closed=False):
    held = HArray1_gp_Pnt(1, len(points))
    for i, p in enumerate(points):
        held.SetValue(i + 1, P(*p))
    made = GeomAPI_Interpolate(held, closed, 1e-7)
    made.Perform()
    return BRepBuilderAPI_MakeEdge(made.Curve()).Edge()


def turned(edges):
    return BRepPrimAPI_MakeRevol(BRepBuilderAPI_MakeFace(wire(*edges)).Face(), gp_Ax1(O, Z)).Shape()


def volume(shape):
    found = GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, found, 1e-9)
    return found.Mass()


Message.DefaultMessenger_s().RemovePrinters(Message_Printer.get_type_descriptor_s())


def step_text(shape, moved=0.0):
    """The shape's STEP file. A moved corner makes it open within a tolerance."""
    writer = STEPControl_Writer()
    writer.Transfer(shape, STEPControl_AsIs)
    path = Path(os.environ.get('TMPDIR', '/tmp')) / f'guard-part-{os.getpid()}.step'
    writer.Write(str(path))
    text = path.read_text()
    path.unlink()
    # No clock in a made file, so the same shape gives the same bytes.
    text = re.sub(r"'\d{4}-\d\d-\d\dT\d\d:\d\d:\d\d'", "'2026-01-01T00:00:00'", text)
    if moved:
        corner = re.search(r"VERTEX_POINT\('[^']*',#(\d+)\)", text).group(1)
        point = re.compile(r"#%s\s*=\s*CARTESIAN_POINT\('([^']*)',\(([^)]*)\)\)" % corner)
        text = point.sub(lambda m: "#%s = CARTESIAN_POINT('%s',(%s))" % (
            corner, m[1], ','.join(repr(float(x) + moved) for x in m[2].split(','))), text, count=1)
    return text


def walls():
    def edges(shape):
        walk, found = TopExp_Explorer(shape, TopAbs_EDGE), []
        while walk.More():
            edge = as_edge(walk.Current())
            if not any(edge.IsSame(other) for other in found):
                found.append(edge)
            walk.Next()
        return found

    def ends(edge):
        curve = BRepAdaptor_Curve(edge)
        return curve.Value(curve.FirstParameter()), curve.Value(curve.LastParameter())

    def upright(edge):
        a, b = ends(edge)
        return abs(a.Z() - b.Z()) > 1 and abs(a.X() - b.X()) + abs(a.Y() - b.Y()) < 1e-6

    def blended(maker, shape, size, wanted=lambda edge: True):
        made = maker(shape)
        for edge in edges(shape):
            if wanted(edge):
                made.Add(size, edge)
        made.Build()
        return made.Shape()

    rounded, bevel = BRepFilletAPI_MakeFillet, BRepFilletAPI_MakeChamfer
    yield 'round_small', blended(rounded, box((0, 0, 0), (60, 40, 20)), 1.0, upright)
    yield 'round_big', blended(rounded, box((0, 0, 0), (60, 40, 20)), 6.0, upright)
    yield 'round_all', blended(rounded, box((0, 0, 0), (60, 40, 24)), 5.0)
    yield 'chamfer', blended(bevel, box((0, 0, 0), (60, 40, 20)), 1.0, upright)
    plate = box((0, 0, 0), (60, 40, 12))
    yield 'bosses', fuse(fuse(plate, cylinder((15, 20, 12), 6, 10)), cylinder((45, 20, 12), 1.5, 10))
    s = cut(box((0, 0, 0), (60, 40, 16)), fuse(cylinder((15, 20, 8), 3, 8), cone((15, 20, 6.2), 0, 3, 1.8)))
    yield 'drilled', cut(cut(s, cylinder((40, 20, -1), 5, 20)), cylinder((40, 20, 10), 8, 7))
    yield 'ell', fuse(plate, box((0, 0, 12), (14, 40, 24)))
    yield 'tower', fuse(plate, box((20, 10, 12), (20, 20, 18)))
    yield 'pocket', cut(box((0, 0, 0), (60, 40, 24)), box((10, 10, 12), (20, 20, 12)))
    yield 'turned', turned([through([(20, 0, 0), (28, 0, 15), (16, 0, 35), (12, 0, 60)]),
                            line((12, 0, 60), (0, 0, 60)), line((0, 0, 60), (0, 0, 0)), line((0, 0, 0), (20, 0, 0))])
    loft = BRepOffsetAPI_ThruSections(True, False, 1e-6)
    for z, k, q in ((0, 1.0, 0.0), (30, 1.25, 0.35), (60, 0.8, 0.7)):
        loft.AddWire(wire(through([(k * (26 + 5 * math.cos(3 * a + q)) * math.cos(a),
                                    k * (18 + 4 * math.cos(2 * a + q)) * math.sin(a), z)
                                   for a in [2 * math.pi * i / 12 for i in range(12)]], True)))
    loft.Build()
    yield 'loft', loft.Shape()
    outline = wire(through([(0, 0, 0), (18, -4, 0), (38, 3, 0), (60, 0, 0)]), line((60, 0, 0), (60, 40, 0)),
                   through([(60, 40, 0), (38, 36, 0), (20, 44, 0), (0, 40, 0)]), line((0, 40, 0), (0, 0, 0)))
    wavy = BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(outline).Face(), gp_Vec(0, 0, 20)).Shape()
    yield 'wavy', wavy
    yield 'wavy_foot', fuse(box((-15, -15, -10), (90, 70, 10)), wavy)
    yield 'cone', cone((0, 0, 0), 30, 18, 40)
    yield 'coneopen', cone((0, 0, 0), 18, 30, 40)
    yield 'ball_cut', cut(ball(25), box((-50, -50, -60), (100, 100, 50)))
    turn = gp_Trsf()
    turn.SetRotation(gp_Ax1(P(60, 0, 0), gp_Dir(0, 1, 0)), math.radians(25))
    yield 'wedge', cut(box((0, 0, 0), (60, 40, 30)),
                       BRepBuilderAPI_Transform(box((-10, -10, 0), (200, 80, 60)), turn).Shape())


def pole():
    """Every part of the pole family: name and shape."""
    def bottomed(points):
        held = Array1_gp_Pnt(1, len(points))
        for i, p in enumerate(points):
            held.SetValue(i + 1, P(*p))
        curve = BRepBuilderAPI_MakeEdge(GeomAPI_PointsToBSpline(held).Curve()).Edge()
        return turned([curve, line(points[-1], (0, 0, 0)), line((0, 0, 0), points[0])])

    dome = lambda: bottomed([(9 * math.cos(i * math.pi / 24), 0, 7 * math.sin(i * math.pi / 24)) for i in range(13)])
    ogive = lambda: bottomed([(7 * (1 - (i / 12) ** 2), 0, 11 * i / 12) for i in range(13)])
    kinds = {
        'ball': (lambda: ball(10.0), 10.0), 'nball': (lambda: spline_form(ball(10.0)), 10.0),
        'cone': (lambda: cone((0, 0, 0), 8.0, 0.0, 12.0), 12.0),
        'ncone': (lambda: spline_form(cone((0, 0, 0), 8.0, 0.0, 12.0)), 12.0),
        'dome': (dome, 7.0), 'ndome': (lambda: spline_form(dome()), 7.0),
        'ogive': (ogive, 11.0), 'nogive': (lambda: spline_form(ogive()), 11.0),
    }

    def posed(f):
        turn, move, size = gp_Trsf(), gp_Trsf(), gp_Trsf()
        turn.SetRotation(gp_Ax1(O, gp_Dir(0.3, -0.7, 0.55)), 0.9)
        move.SetTranslation(gp_Vec(31.7, -12.3, 8.9))
        size.SetScale(O, f)
        return move.Multiplied(turn).Multiplied(size)

    offsets = [0.0, 1e-7, -1e-7, 1e-4, -1e-4, 1e-2, -1e-2]
    for kind, (make, tip) in kinds.items():
        base = make()
        for tilt in (10, 30, 45, 60, 90):
            for b in offsets:
                t, az = math.radians(tilt), 0.4 if tilt in (30, 60) else 0.0
                n = (math.sin(t) * math.cos(az), math.sin(t) * math.sin(az), math.cos(t))
                d = tip * n[2] + b
                flat = BRepBuilderAPI_MakeFace(gp_Pln(P(*[c * d for c in n]), gp_Dir(*n))).Face()
                half = BRepPrimAPI_MakeHalfSpace(flat, P(*[c * (d + 100) for c in n])).Solid()
                for part, op in (('cap', BRepAlgoAPI_Common), ('rest', BRepAlgoAPI_Cut)):
                    name = f'{kind}_t{tilt}_b{b:g}_{part}'
                    shape = op(base, half).Shape()
                    if volume(shape) < 1e-3 or not BRepCheck_Analyzer(shape).IsValid():
                        continue
                    yield name, shape
                    if (offsets.index(b) + tilt // 15) % 3 == 0:
                        f = 0.13 if part == 'cap' else 7.0
                        yield f'{name}_p1_s{f:g}', BRepBuilderAPI_Transform(shape, posed(f), True).Shape()


def dented(width, height, at, i, j, depth, up, n=24):
    """A slab whose one face is a flat spline with one control pushed in."""
    p, inner = 3, n - 3
    flat = [0.0] * (p + 1) + [k / inner for k in range(1, inner)] + [1.0] * (p + 1)
    greville = [sum(flat[k + 1:k + p + 1]) / p for k in range(n)]
    poles = Array2_gp_Pnt(1, n, 1, n)
    for a in range(n):
        for b in range(n):
            z = at[2] - (depth if (a, b) == (i, j) else 0.0)
            poles.SetValue(a + 1, b + 1, P(at[0] + width * greville[a], at[1] + height * greville[b], z))
    knots, mults = Array1_double(1, inner + 1), Array1_int(1, inner + 1)
    for k in range(inner + 1):
        knots.SetValue(k + 1, k / inner)
        mults.SetValue(k + 1, p + 1 if k in (0, inner) else 1)
    surface = Geom_BSplineSurface(poles, knots, knots, mults, mults, p, p)
    face = BRepBuilderAPI_MakeFace(surface, 1e-7).Face()
    prism = BRepPrimAPI_MakePrism(face, gp_Vec(0, 0, up)).Shape()
    sewing = BRepBuilderAPI_Sewing(1e-7)
    walk = TopExp_Explorer(prism, TopAbs_FACE)
    while walk.More():
        sewing.Add(as_face(walk.Current()))
        walk.Next()
    sewing.Perform()
    walk = TopExp_Explorer(sewing.SewedShape(), TopAbs_SHELL)
    shape = BRepBuilderAPI_MakeSolid(as_shell(walk.Current())).Solid()
    if volume(shape) < 0:
        shape.Reverse()
    return shape


def grooved():
    """A long bar with a shallow groove, whose whole side is one surface with sharp
    corners in it, and its volume by formula."""
    # By radius and height.
    side = [(20.0, 0.0), (20.0, 51.0), (19.8, 51.2), (19.8, 51.4), (20.0, 51.6), (20.0, 100.0)]
    poles = Array1_gp_Pnt(1, len(side))
    knots, mults = Array1_double(1, len(side)), Array1_int(1, len(side))
    along = 0.0
    for k, (r, z) in enumerate(side):
        along += math.dist(side[max(k - 1, 0)], side[k])
        poles.SetValue(k + 1, P(r, 0, z))
        knots.SetValue(k + 1, along)
        mults.SetValue(k + 1, 2 if k in (0, len(side) - 1) else 1)
    profile = BRepBuilderAPI_MakeEdge(Geom_BSplineCurve(poles, knots, mults, 1)).Edge()
    bar = turned([profile, line((20, 0, 100), (0, 0, 100)), line((0, 0, 100), (0, 0, 0)),
                  line((0, 0, 0), (20, 0, 0))])
    return bar, sum(math.pi * (z - y) * (q * q + q * r + r * r) / 3
                    for (q, y), (r, z) in zip(side, side[1:]))


def product(a, b):
    """One turn after another, as quaternions."""
    w, x, y, z = a
    s, t, u, v = b
    return (w*s - x*t - y*u - z*v, w*t + x*s + y*v - z*u, w*u - x*v + y*s + z*t, w*v + x*u - y*t + z*s)


def round_parts():
    """Each part with the cuts to make: a half on either side of a plane along the
    axis, and a slot along the tube. The plane leans off the axis by so little that
    its ellipses are up to 1e16 mm long."""
    turn, foot = (7, 2, -3, 5), tuple(map(Fraction, ('31.7', '-12.3', '8.9')))

    def turned_by(q, v):
        _, *moved = product(product(q, (0, *v)), (q[0], *(-c for c in q[1:])))
        return [Fraction(c) / sum(k * k for k in q) for c in moved]

    def placed(shape):
        move = gp_Trsf()
        w, x, y, z = (c / math.sqrt(sum(k * k for k in turn)) for c in turn)
        move.SetRotation(gp_Quaternion(x, y, z, w))
        move.SetTranslationPart(gp_Vec(*map(float, foot)))
        return BRepBuilderAPI_Transform(shape, move, True).Shape()

    def digits(value):
        whole = round(abs(value) * 10**30)
        return f"{'-' if value < 0 else ''}{whole // 10**30}.{whole % 10**30:030d}"

    def step(kind, height, size, low, *turns):
        """A block with its low corner at `low`, turned about the middle of the axis."""
        q = turn
        for one in turns:
            q = product(q, one)
        at = [a + b + c for a, b, c in zip(foot, turned_by(turn, (0, 0, Fraction(height, 2))), turned_by(q, low))]
        return [{'id': 'tool', 'op': 'block', 'size': [number(v) for v in size],
                 'pose': {'rotation': [digits(Fraction(c)) for c in q], 'translation': [digits(c) for c in at]}},
                {'id': 'cut', 'op': 'boolean', 'kind': kind, 'target': 'part', 'tool': 'tool'}]

    def half(kind, height, lean):
        return step(kind, height, (200, 200, 200), (-100, -100, 0), (1, 0, Fraction(lean) / 2, 0), (1, 0, 1, 0))

    def across(y):
        return (y * math.sqrt(225 - y * y) + 225 * math.asin(y / 15)) / 2 - 12 * y

    tube = math.pi * (15**2 - 10**2) * 40
    yield ('tube', placed(cut(cylinder((0, 0, 0), 15, 40), cylinder((0, 0, -1), 10, 50))), {
        'half': half('intersect', 40, '1e-15'), 'other-half': half('subtract', 40, '1e-12'),
        'slot': step('subtract', 40, (20, 4, 100), (12, -2, -50), (1, Fraction('1e-12') / 2, 0, 0)),
    }, {'open': tube, 'half': tube / 2, 'other-half': tube / 2, 'slot': tube - 40 * (across(2) - across(-2))})
    sleeve = math.pi * 20 * ((12**2 + 12 * 8 + 8**2) / 3 - 3**2)
    yield ('sleeve', placed(cut(cone((0, 0, 0), 12, 8, 20), cylinder((0, 0, -1), 3, 30))), {
        'half': half('intersect', 20, '1e-15'), 'other-half': half('subtract', 20, '1e-9'),
    }, {'open': sleeve, 'half': sleeve / 2, 'other-half': sleeve / 2})


def touching():
    """Parts whose faces come to one place with two corners, or a hair beside a pole."""
    turn = gp_Trsf()
    turn.SetRotation(gp_Quaternion(3 / math.sqrt(39), -1 / math.sqrt(39), 5 / math.sqrt(39), 2 / math.sqrt(39)))
    turn.SetTranslationPart(gp_Vec(31.7, -12.3, 8.9))
    plate = cut(box((0, 0, 0), (50, 36, 20)), box((12, 8, 8), (26, 20, 20)))
    bore = BRepPrimAPI_MakeCylinder(gp_Ax2(P(25, -5, 12), gp_Dir(0, 1, 0)), 4, 50).Shape()
    text = step_text(BRepBuilderAPI_Transform(cut(plate, bore), turn, True).Shape())
    text = re.sub(r"(DIRECTION\('',\()([^)]*)", lambda found: found[1] + ','.join(
        f'{float(value):.5f}' for value in found[2].split(',')), text)
    yield 'touch-bore', text, 50 * 36 * 20 - 26 * 20 * 12 - math.pi * 4**2 * 16

    text = step_text(fuse(cone((0, 0, 0), 10, 0, 20), cone((0, 0, -12), 0, 10, 12)))
    corners = set(re.findall(r"VERTEX_POINT\('',#(\d+)\)", text))

    chance = random.Random(2)

    def moved(found):
        """Each corner its own way. Moved all one way, they stay where edges cross no pole."""
        if found[1] not in corners:
            return found[0]
        way = [chance.gauss(0, 1) for _ in range(3)]
        at = (float(value) + 3e-6 * by / math.hypot(*way) for value, by in zip(found[2].split(','), way))
        return f"#{found[1]} = CARTESIAN_POINT('',({','.join(f'{value:.12f}' for value in at)}))"
    text = re.sub(r"#(\d+) = CARTESIAN_POINT\('',\(([^)]*)\)\s*\)", moved, text)
    yield 'touch-tip', text, math.pi * 10**2 * (20 + 12) / 3


STILL = ['1', '0', '0', '0']
# The control each dented plate has pushed in.
DENTS = [(3, 3), (7, 4), (12, 12), (17, 6), (5, 16), (20, 20), (9, 9), (15, 3), (2, 12), (21, 8), (12, 4), (6, 11)]


def number(value):
    return f'{value:.9f}'.rstrip('0').rstrip('.')


def pose(at):
    return {'rotation': STILL, 'translation': [number(c) for c in at or (0, 0, 0)]}


def primitive(kind, at=(0, 0, 0), **sizes):
    return {'id': 'tool', 'op': kind, **{k: number(v) for k, v in sizes.items()}, 'pose': pose(at)}


def cuts():
    """Each case: name, the part's shape, whether its corner is moved, and its
    steps. A tool is a primitive step or a shape."""
    def sphere(r, at):
        return (lambda: ball(r, at)), primitive('sphere', at, radius=r)

    def rod(r, h, at):
        return (lambda: cylinder(at, r, h)), primitive('cylinder', at, radius=r, height=h)

    def ring(major, minor, at):
        return None, primitive('torus', at, major=major, minor=minor)

    def slab_step(size):
        return {'id': 'base', 'op': 'block', 'size': [number(v) for v in size], 'pose': pose(None)}

    block = (lambda: box((0, 0, 0), (60, 60, 40)), slab_step((60, 60, 40)))
    c = [30, 30, 20]
    spline_ball = lambda r: (lambda: spline_form(ball(r, c)))
    islands = [
        ('island-nball', spline_ball(2)),
        ('island-ball', sphere(2, c)[1]),
        ('island-ncone', lambda: spline_form(cone((30, 30, 18.4), 1.7, 0.001, 3.2))),
        ('island-torus', ring(1.0, 0.37, c)[1]),
        ('island-cyl', rod(1.4, 4, [30, 30, 18])[1]),
        ('far-boss', rod(1.4, 4, [55, 5, 39])[1]),
        ('none', None),
    ]
    for hollow, tool in (('nball', spline_ball(7)), ('ball', sphere(7, c)[1])):
        for imported in (True, False):
            for name, island in islands:
                steps = [('subtract', tool)] + ([('union', island)] if island else [])
                yield f'g-{hollow}-{name}-{"i" if imported else "r"}', block, imported, steps
    plate = (lambda: box((0, 0, 0), (20, 20, 10)), slab_step((20, 20, 10)))
    edges = [([8.615289, -0.127504, 11.598736], 2.12979), ([11.63095, 0.710758, 5.095204], 6.41547),
             ([10, 0, 11], 2), ([10, 0, 10], 3), ([10, 1, 10.5], 3), ([10, 10, 10.5], 3), ([10, 0.5, 11], 2.5)]
    for k, (at, r) in enumerate(edges):
        for op in ('subtract', 'union'):
            for imported in (True, False):
                yield f'g-edge-{k}-{op}-{"i" if imported else "r"}', plate, imported, [(op, sphere(r, at)[1])]
    big = (lambda: ball(6), {'id': 'base', 'op': 'sphere', 'radius': '6', 'pose': pose(None)})
    for k, (at, r) in enumerate([([2.093367, 5.785953, 4.399314], 3.336681), ([0, 6, 4], 3), ([6, 0, 0], 3),
                                 ([0, 0, 6], 3), ([4, 4, 4], 4)]):
        for op in ('subtract', 'union'):
            yield f'g-twoballs-{k}-{op}', big, True, [(op, sphere(r, at)[1])]
    slab = (lambda: box((0, 0, 0), (60, 40, 10)), slab_step((60, 40, 10)))
    for k, (i, j) in enumerate(DENTS):
        tool = lambda i=i, j=j: dented(40.0, 30.0, (10.0, 5.0, 10.0), i, j, 1.5, 5.0)
        yield f'd-tool-sub-{k}', slab, True, [('subtract', tool)]
        yield f'd-tool-uni-{k}', slab, True, [('union', tool)]
        part = (lambda i=i, j=j: dented(60.0, 40.0, (0.0, 0.0, 10.0), i, j, -1.5, -10.0), None)
        under = {'id': 'tool', 'op': 'block', 'size': ['80', '60', '5'], 'pose': pose((-10, -10, 10))}
        yield f'd-base-sub-{k}', part, True, [('subtract', under)]


def ellipsoids():
    """Spline ellipsoids and spheroids as cutting tools. Each block meets its
    ellipsoid in one plane, so every volume is a box and a cap of a ball:
    name, shape, the steps and what they give."""
    def scaled(matrix, centre, radius=5.0):
        turned = gp_GTrsf()
        for i in range(3):
            for j in range(3):
                turned.SetValue(i + 1, j + 1, matrix[i][j])
        turned.SetTranslationPart(gp_XYZ(*centre))
        return BRepBuilderAPI_GTransform(spline_form(ball(radius)), turned, True).Shape()

    def revolved(centre):
        half = gp_Elips(gp_Ax2(P(*centre), gp_Dir(0, 1, 0), Z), 9.0, 5.0)
        edge = BRepBuilderAPI_MakeEdge(half, 0.0, math.pi).Edge()
        face = BRepPrimAPI_MakeRevol(edge, gp_Ax1(P(*centre), Z)).Shape()
        shell, builder = TopoDS_Shell(), BRep_Builder()
        builder.MakeShell(shell)
        builder.Add(shell, face)
        solid = BRepBuilderAPI_MakeSolid(shell).Solid()
        BRepLib.OrientClosedSolid_s(solid)
        return spline_form(solid)

    def about(axis, angle):
        length = math.hypot(*axis)
        x, y, z = (c / length for c in axis)
        c, s, v = math.cos(angle), math.sin(angle), 1 - math.cos(angle)
        return [[c + x * x * v, x * y * v - z * s, x * z * v + y * s],
                [y * x * v + z * s, c + y * y * v, y * z * v - x * s],
                [z * x * v - y * s, z * y * v + x * s, c + z * z * v]]

    centre = (20.0, 20.0, 20.0)
    squash = [[1.0, 0, 0], [0, 0.6, 0], [0, 0, 1.8]]
    turn = about((1.0, 2.0, 3.0), 0.7)
    kinds = {
        # Matrices take the ball of radius 5 to the ellipsoid.
        'scaled': (squash, scaled(squash, centre)),
        'oblate': ([[1.4, 0, 0], [0, 1.4, 0], [0, 0, 0.5]],
                   scaled([[1.4, 0, 0], [0, 1.4, 0], [0, 0, 0.5]], centre)),
        'revolved': ([[1.0, 0, 0], [0, 1.0, 0], [0, 0, 1.8]], revolved(centre)),
        'tilted': ([[sum(turn[i][k] * squash[k][j] for k in range(3)) for j in range(3)] for i in range(3)], None),
    }
    for name, (matrix, shape) in kinds.items():
        shape = shape or scaled(matrix, centre)
        half = [5.0 * math.hypot(*matrix[k]) for k in range(3)]
        determinant = sum(matrix[0][i] * (matrix[1][(i + 1) % 3] * matrix[2][(i + 2) % 3]
                                          - matrix[1][(i + 2) % 3] * matrix[2][(i + 1) % 3]) for i in range(3))
        whole = 4 * math.pi / 3 * 125 * determinant
        steps, truth = {'open': None}, {'open': whole}
        for step, axis, t in (('cut', 0, 0.26), ('join', 1, 0.3), ('trim', 2, -0.35)):
            low = [c - h - 3 for c, h in zip(centre, half)]
            high = [c + h + 3 for c, h in zip(centre, half)]
            low[axis] = centre[axis] + t * half[axis]
            low = [round(v, 6) for v in low]
            size = [round(h - a, 6) for a, h in zip(low, high)]
            # The plane as written, in the ball's own measure.
            at = (low[axis] - centre[axis]) / half[axis]
            cap = whole * (1 - at) ** 2 * (2 + at) / 4
            box_volume = size[0] * size[1] * size[2]
            block_step = {'id': 'tool', 'op': 'block', 'size': [number(v) for v in size], 'pose': pose(low)}
            kind, target, tool = {'cut': ('subtract', 'tool', 'part'), 'join': ('union', 'part', 'tool'),
                                  'trim': ('subtract', 'part', 'tool')}[step]
            steps[step] = [block_step, {'id': step, 'op': 'boolean', 'kind': kind, 'target': target, 'tool': tool}]
            truth[step] = {'cut': box_volume - cap, 'join': box_volume + whole - cap, 'trim': whole - cap}[step]
        if name in ('scaled', 'revolved'):
            # The other side of one plane: the block holds all of the ellipsoid
            # but a cap.
            low, size = {'scaled': ((10.5, 12.5, 6.5), (10.8, 15.0, 27.0)),
                         'revolved': ((10.5434, 10.5, 6.5), (10.7726, 19.0, 27.0))}[name]
            at = (low[0] + size[0] - centre[0]) / half[0]
            cap = whole * (1 - at) ** 2 * (2 + at) / 4
            steps['cut2'] = [{'id': 'tool', 'op': 'block', 'size': [number(v) for v in size], 'pose': pose(low)},
                             {'id': 'cut2', 'op': 'boolean', 'kind': 'subtract', 'target': 'tool', 'tool': 'part'}]
            truth['cut2'] = size[0] * size[1] * size[2] - (whole - cap)
            # Blocks that meet the ellipsoid in more than one plane, judged by
            # OpenCASCADE.
            for step, kind, at, size in (
                    ('join2', 'union', (20.7, 20.18, 19.1), (8, 4.8, 14.4)),
                    ('trim2', 'subtract', (18.7274, 10.5, 18.38), (9.9566, 19, 18))):
                steps[step] = [{'id': 'tool', 'op': 'block', 'size': [number(v) for v in size], 'pose': pose(at)},
                               {'id': step, 'op': 'boolean', 'kind': kind, 'target': 'part', 'tool': 'tool'}]
        yield name, shape, steps, truth


class Out:
    def __init__(self, folder):
        self.folder = Path(folder).resolve()
        self.folder.mkdir(parents=True, exist_ok=True)
        self.lines = []

    def file(self, name, text):
        path = self.folder / f'{name}.step'
        path.write_text(text)
        return str(path)

    def part(self, name, **more):
        self.lines.append({'part': name, **more})


def write_cut(out, name, base, imported, steps):
    """A case as a part and its recipe steps. The file that is opened is the
    part; where the case starts from a primitive, the spline tool is."""
    shape, step = base
    made = []

    def tool_step(tool, k):
        if callable(tool):
            path = out.file(f'{name}.tool{k}', step_text(tool()))
            return {'id': f'tool{k}', 'op': 'import_step', 'file': {'name': f'tool{k}.step', 'sha256': path},
                    'pose': pose(None)}
        return {**tool, 'id': f'tool{k}'}

    if imported:
        path = out.file(name, step_text(shape(), moved=0.0017))
        target = 'part'
    else:
        first = next((k for k, (_, tool) in enumerate(steps) if callable(tool)), None)
        if first is None:
            return  # primitives only: nothing is opened, so nothing to guard here
        path = out.file(name, step_text(steps[first][1]()))
        made.append(step)
        target = 'base'
    for k, (op, tool) in enumerate(steps):
        if not imported and callable(tool) and k == first:
            tool_id = 'part'
        else:
            made.append(tool_step(tool, k))
            tool_id = f'tool{k}'
        made.append({'id': f'cut{k}', 'op': 'boolean', 'kind': op, 'target': target, 'tool': tool_id})
        target = f'cut{k}'
    out.part(name, file=path, steps={'open': None, 'cut': made}, work=100_000_000)


def main():
    out = Out(sys.argv[1])
    for name, shape in walls():
        out.part(f'walls-{name}', file=out.file(f'walls-{name}', step_text(shape)))
    for name, shape in pole():
        out.part(f'pole-{name}', file=out.file(f'pole-{name}', step_text(shape)))
    for k, (i, j) in enumerate(DENTS):
        plate = dented(40.0, 30.0, (10.0, 5.0, 10.0), i, j, 1.5, 5.0)
        out.part(f'd-plate-{k}', file=out.file(f'd-plate-{k}', step_text(plate)))
    for name, shape, steps, truth in ellipsoids():
        out.part(f'e-{name}', file=out.file(f'e-{name}', step_text(shape)), steps=steps, truth=truth)
    bar, volume = grooved()
    # Its drawing once took minutes, or left the side out.
    out.part('crease-turned', file=out.file('crease-turned', step_text(bar)), steps={'open': None},
             chord='0.01', truth={'open': volume}, work=2_000_000)
    for name, shape, steps, truth in round_parts():
        out.part(f'axis-{name}', file=out.file(f'axis-{name}', step_text(shape)), steps={'open': None, **steps},
                 truth=truth, chord='0.01')
    for name, text, solid in touching():
        out.part(name, file=out.file(name, text), steps={'open': None}, truth={'open': solid}, chord='0.01')
    for case in cuts():
        write_cut(out, *case)
    (out.folder / 'made.jsonl').write_text(''.join(json.dumps(line) + '\n' for line in out.lines))
    print(len(out.lines), 'parts')


if __name__ == '__main__':
    main()
