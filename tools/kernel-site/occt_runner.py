#!/usr/bin/env python3
"""OpenCASCADE adapter for tools/kernel-site/measure.py.

Runs one fixed case or timing job with OCP (OpenCASCADE Python), writes any
STEP/IGES files asked for, and prints one JSON result. A small result always
contains its own measured values; the site checker verifies them against the
case's outside definition.
"""
from __future__ import annotations

import json
import math
import os
from pathlib import Path
import sys
import time

# OCP imports happen before any timed section, so timing excludes import time.
from OCP.Bnd import Bnd_Box
from OCP.BRep import BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Surface
from OCP.BRepAlgoAPI import BRepAlgoAPI_Common, BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse, BRepAlgoAPI_Section
from OCP.BRepBndLib import BRepBndLib
from OCP.BRepBuilderAPI import (
    BRepBuilderAPI_MakeEdge,
    BRepBuilderAPI_MakeFace,
    BRepBuilderAPI_MakePolygon,
    BRepBuilderAPI_MakeSolid,
    BRepBuilderAPI_MakeWire,
    BRepBuilderAPI_Sewing,
    BRepBuilderAPI_Transform,
)
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.BRepGProp import BRepGProp
from OCP.BRepOffset import BRepOffset_MakeOffset, BRepOffset_Mode
from OCP.BRepOffsetAPI import BRepOffsetAPI_DraftAngle
from OCP.BRepOffsetAPI import (
    BRepOffsetAPI_MakeThickSolid,
    BRepOffsetAPI_MakePipeShell,
    BRepOffsetAPI_ThruSections,
)
from OCP.BRepPrimAPI import (
    BRepPrimAPI_MakeBox,
    BRepPrimAPI_MakeCone,
    BRepPrimAPI_MakeCylinder,
    BRepPrimAPI_MakePrism,
    BRepPrimAPI_MakeRevol,
    BRepPrimAPI_MakeSphere,
    BRepPrimAPI_MakeTorus,
)
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from OCP.Geom import Geom_BezierCurve, Geom_Circle, Geom_Ellipse
from OCP.GeomAPI import GeomAPI_Interpolate, GeomAPI_PointsToBSpline
from OCP.GeomAbs import GeomAbs_Arc, GeomAbs_Intersection, GeomAbs_JoinType, GeomAbs_Line, GeomAbs_Plane
from OCP.gp import gp_Ax1, gp_Ax2, gp_Circ, gp_Dir, gp_Elips, gp_Pln, gp_Pnt, gp_Trsf, gp_Vec
from OCP.HLRBRep import HLRBRep_Algo, HLRBRep_HLRToShape
from OCP.HLRAlgo import HLRAlgo_Projector
from OCP.IGESControl import IGESControl_Reader, IGESControl_Writer
from OCP.IFSelect import IFSelect_RetDone
from OCP.Message import Message, Message_Printer
from OCP.STEPControl import STEPControl_Reader, STEPControl_Writer, STEPControl_AsIs
from OCP.OCP.collections import Array1_gp_Pnt as TColgp_Array1OfPnt, HArray1_gp_Pnt as TColgp_HArray1OfPnt
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_REVERSED, TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS

Message.DefaultMessenger_s().RemovePrinters(Message_Printer.get_type_descriptor_s())

PI = math.pi


def walk(shape, kind):
    from OCP import TopAbs
    from OCP.TopExp import TopExp_Explorer
    from OCP.TopoDS import TopoDS as TD
    cast = getattr(TD, kind.title())
    found, out = TopExp_Explorer(shape, getattr(TopAbs, "TopAbs_" + kind.upper())), []
    while found.More():
        item = cast(found.Current())
        if not any(item.IsSame(other) for other in out):
            out.append(item)
        found.Next()
    return out


def bbox(shape):
    b = Bnd_Box()
    BRepBndLib.Add_s(shape, b, False)
    lo, hi = b.CornerMin(), b.CornerMax()
    return [lo.X(), lo.Y(), lo.Z(), hi.X(), hi.Y(), hi.Z()]


def volume(shape):
    props = GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, props)
    return props.Mass()


def is_valid(shape):
    return bool(BRepCheck_Analyzer(shape).IsValid())


def solid_count(shape):
    return len(walk(shape, "solid"))


from OCP.GProp import GProp_GProps


def translate(shape, vec):
    t = gp_Trsf()
    t.SetTranslation(gp_Vec(*vec))
    return BRepBuilderAPI_Transform(shape, t, True).Shape()


def rotate(shape, axis, angle_deg):
    t = gp_Trsf()
    t.SetRotation(gp_Ax1(gp_Pnt(*axis[0]), gp_Dir(*axis[1])), math.radians(angle_deg))
    return BRepBuilderAPI_Transform(shape, t, True).Shape()


def build_primitive(spec):
    kind = spec["type"]
    if kind == "box":
        size = spec["size"]
        base = spec.get("base", spec.get("translation", [0, 0, 0]))
        if base == [0, 0, 0]:
            return BRepPrimAPI_MakeBox(float(size[0]), float(size[1]), float(size[2])).Shape()
        return BRepPrimAPI_MakeBox(gp_Pnt(*base), float(size[0]), float(size[1]), float(size[2])).Shape()
    if kind == "cylinder":
        base = spec.get("base", [0, 0, 0])
        axis = spec.get("axis", [0, 0, 1])
        return BRepPrimAPI_MakeCylinder(
            gp_Ax2(gp_Pnt(*base), gp_Dir(*axis)), float(spec["radius"]), float(spec["height"])
        ).Shape()
    if kind == "sphere":
        base = spec.get("base", [0, 0, 0])
        return BRepPrimAPI_MakeSphere(gp_Pnt(*base), float(spec["radius"])).Shape()
    if kind == "cone":
        base = spec.get("base", [0, 0, 0])
        return BRepPrimAPI_MakeCone(
            gp_Ax2(gp_Pnt(*base), gp_Dir(0, 0, 1)), float(spec["r1"]), float(spec["r2"]), float(spec["height"])
        ).Shape()
    if kind == "torus":
        return BRepPrimAPI_MakeTorus(float(spec["major"]), float(spec["minor"])).Shape()
    raise ValueError(f"unknown solid {kind}")


def boolean(a, b, op):
    if op == "cut":
        maker = BRepAlgoAPI_Cut(a, b)
    elif op == "union":
        maker = BRepAlgoAPI_Fuse(a, b)
    elif op == "common":
        maker = BRepAlgoAPI_Common(a, b)
    else:
        raise ValueError(op)
    maker.Build()
    if not maker.IsDone():
        raise RuntimeError(f"boolean {op} not done")
    return maker.Shape()


def edge_length_curve(edge):
    curve = BRepAdaptor_Curve(edge)
    first, last = curve.FirstParameter(), curve.LastParameter()
    return GProp_GProps(), first, last


def linear_length(shape):
    props = GProp_GProps()
    BRepGProp.LinearProperties_s(shape, props)
    return props.Mass()


def find_edges_by_midpoint(shape, points, tol=1e-4):
    edges = walk(shape, "edge")
    found = []
    for pt in points:
        best = None
        best_d = 1e9
        for edge in edges:
            curve = BRepAdaptor_Curve(edge)
            if curve.GetType() != GeomAbs_Line:
                continue
            a, b = curve.FirstParameter(), curve.LastParameter()
            p0, p1 = curve.Value(a), curve.Value(b)
            mid = ((p0.X() + p1.X()) / 2, (p0.Y() + p1.Y()) / 2, (p0.Z() + p1.Z()) / 2)
            d = math.dist(mid, pt)
            if d < best_d:
                best_d = d
                best = edge
        if best is None or best_d > max(tol, 1.5):
            raise RuntimeError(f"no line edge near {pt} (nearest {best_d})")
        if not any(best.IsSame(e) for e in found):
            found.append(best)
    return found


def find_edges_by_axes(shape, kind, **kw):
    if kind == "cyl_rim":
        z = float(kw["z"])
        out = []
        for edge in walk(shape, "edge"):
            curve = BRepAdaptor_Curve(edge)
            a, b = curve.FirstParameter(), curve.LastParameter()
            p0, p1 = curve.Value(a), curve.Value(b)
            if abs(p0.Z() - z) < 1e-4 and abs(p1.Z() - z) < 1e-4:
                out.append(edge)
        if not out:
            raise RuntimeError("no cylinder rim edge")
        return out
    raise ValueError(kind)


def fillet(shape, edges, mode, radius):
    maker = BRepFilletAPI_MakeFillet(shape)
    added = 0
    for edge in edges:
        if mode == "constant":
            if maker.Contour(edge) == 0:
                added += 1
            maker.Add(float(radius), edge)
        elif mode == "variable":
            r1, r2 = radius
            # OCP takes the start radius first, then the end radius along the
            # edge's natural parameter.
            maker.Add(float(r1), float(r2), edge)
            added += 1
        else:
            raise ValueError(mode)
    if not added:
        raise RuntimeError("no edge selected")
    maker.Build()
    if not maker.IsDone():
        raise RuntimeError("fillet not done")
    return maker.Shape()


def mesh_face_box(width, height, plane="xy"):
    p = BRepBuilderAPI_MakePolygon()
    p.Add(gp_Pnt(0, 0, 0))
    if plane == "xy":
        p.Add(gp_Pnt(width, 0, 0))
        p.Add(gp_Pnt(width, height, 0))
        p.Add(gp_Pnt(0, height, 0))
    else:
        p.Add(gp_Pnt(width, 0, 0))
        p.Add(gp_Pnt(width, 0, height))
        p.Add(gp_Pnt(0, 0, height))
    p.Close()
    return BRepBuilderAPI_MakeFace(p.Wire()).Face()


def make_circle_wire(radius, z=0.0, center=(0, 0)):
    circ = gp_Circ(gp_Ax2(gp_Pnt(center[0], center[1], z), gp_Dir(0, 0, 1)), float(radius))
    edge = BRepBuilderAPI_MakeEdge(circ).Edge()
    return BRepBuilderAPI_MakeWire(edge).Wire()


def make_rect_wire(w, h, z=0.0):
    p = BRepBuilderAPI_MakePolygon()
    p.Add(gp_Pnt(-w / 2, -h / 2, z))
    p.Add(gp_Pnt(w / 2, -h / 2, z))
    p.Add(gp_Pnt(w / 2, h / 2, z))
    p.Add(gp_Pnt(-w / 2, h / 2, z))
    p.Close()
    return p.Wire()


def make_ellipse_wire(a, b, z=0.0):
    el = Geom_Ellipse(gp_Ax2(gp_Pnt(0, 0, z), gp_Dir(0, 0, 1)), float(a), float(b))
    edge = BRepBuilderAPI_MakeEdge(el).Edge()
    return BRepBuilderAPI_MakeWire(edge).Wire()


def make_bezier_edge(points):
    arr = TColgp_Array1OfPnt(1, len(points))
    for i, p in enumerate(points, 1):
        arr.SetValue(i, gp_Pnt(float(p[0]), float(p[1]), 0.0))
    curve = Geom_BezierCurve(arr)
    return BRepBuilderAPI_MakeEdge(curve).Edge()


def loft_wires(wires):
    ts = BRepOffsetAPI_ThruSections(True, True, 1e-5)
    for wire in wires:
        ts.AddWire(wire)
    ts.Build()
    if not ts.IsDone():
        raise RuntimeError("loft not done")
    return ts.Shape()


def write_step(shape, path):
    writer = STEPControl_Writer()
    writer.Transfer(shape, STEPControl_AsIs)
    status = writer.Write(str(path))
    if status != IFSelect_RetDone:
        raise RuntimeError(f"STEP write failed: {status}")


_WRITE_STEP = True


def maybe_write_step(shape, path):
    if _WRITE_STEP:
        write_step(shape, path)


def write_iges(shape, path):
    writer = IGESControl_Writer()
    writer.AddShape(shape)
    writer.ComputeModel()
    status = writer.Write(str(path))
    if status is False:
        raise RuntimeError("IGES write failed")


def read_file(path):
    p = Path(path)
    ext = p.suffix.lower()
    if ext in (".igs", ".iges"):
        reader = IGESControl_Reader()
    else:
        reader = STEPControl_Reader()
    status = reader.ReadFile(str(path))
    if status != IFSelect_RetDone:
        raise RuntimeError(f"read failed: {status}")
    reader.TransferRoots()
    return reader.OneShape()


def as_solid(shape):
    if shape.ShapeType() == 5:
        return shape
    sols = walk(shape, "solid")
    return sols[0] if sols else shape


def section_length(shape, origin, normal):
    pln = gp_Pln(gp_Pnt(*[float(v) for v in origin]), gp_Dir(*[float(v) for v in normal]))
    sec = BRepAlgoAPI_Section(shape, pln)
    sec.Build()
    if not sec.IsDone():
        raise RuntimeError("section not done")
    out = sec.Shape()
    return linear_length(out), len(walk(out, "edge"))


def hidden_line_shapes(shape, direction):
    """Visible and hidden compounds of OCCT's HLR in projector coordinates."""
    hlr = HLRBRep_Algo()
    hlr.Add(shape)
    # The projector looks along -Z of its axis; place +Z along the view
    # direction so a direction pointing toward the viewer matches.
    proj = HLRAlgo_Projector(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(*[float(v) for v in direction])))
    hlr.Projector(proj)
    hlr.Update()
    hlr.Hide()
    return HLRBRep_HLRToShape(hlr)


def hidden_line_strokes(shape, direction):
    """Visible and hidden HLR edges as projected 2D polylines."""
    shapes = hidden_line_shapes(shape, direction)
    out = []
    groups = (
        ("visible", (shapes.VCompound(), shapes.OutLineVCompound(), shapes.Rg1LineVCompound())),
        ("hidden", (shapes.HCompound(), shapes.OutLineHCompound(), shapes.Rg1LineHCompound())),
    )
    for visibility, compounds in groups:
        for comp in compounds:
            if comp is None or comp.IsNull():
                continue
            for edge in walk(comp, "edge"):
                c = BRepAdaptor_Curve(edge)
                t0, t1 = c.FirstParameter(), c.LastParameter()
                if not (math.isfinite(t0) and math.isfinite(t1)) or abs(t1 - t0) < 1e-12:
                    continue
                n = 2 if c.GetType() == GeomAbs_Line else 64
                pts = []
                for i in range(n + 1):
                    p = c.Value(t0 + (t1 - t0) * i / n)
                    pts.append([p.X(), p.Y()])
                if len(pts) >= 2:
                    out.append({"visibility": visibility, "points": pts})
    return out


def hidden_line_lengths(shape, direction):
    """Projected visible and hidden line lengths from OCCT's HLR."""
    shapes = hidden_line_shapes(shape, direction)
    vis = 0.0
    hid = 0.0
    for comp in (shapes.VCompound(), shapes.OutLineVCompound(), shapes.Rg1LineVCompound()):
        if comp is not None and not comp.IsNull():
            vis += linear_length(comp)
    for comp in (shapes.HCompound(), shapes.OutLineHCompound(), shapes.Rg1LineHCompound()):
        if comp is not None and not comp.IsNull():
            hid += linear_length(comp)
    return vis, hid


def smooth_interp(points):
    arr = TColgp_HArray1OfPnt(1, len(points))
    for i, p in enumerate(points, 1):
        arr.SetValue(i, gp_Pnt(*p))
    interp = GeomAPI_Interpolate(arr, False, 1e-7)
    interp.Perform()
    return interp.Curve()


def pipe_along(points, profile_radius, start_point, tangent):
    curve = smooth_interp(points)
    edge = BRepBuilderAPI_MakeEdge(curve).Edge()
    spine = BRepBuilderAPI_MakeWire(edge).Wire()
    ax = gp_Ax2(gp_Pnt(*start_point), gp_Dir(*tangent))
    circ = gp_Circ(ax, float(profile_radius))
    prof = BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(circ).Edge()).Wire()
    maker = BRepOffsetAPI_MakePipeShell(spine)
    maker.SetMode(False)  # corrected Frenet, circular section is frame-invariant
    maker.Add(prof, False, False)
    maker.Build()
    if not maker.IsDone():
        raise RuntimeError("pipe shell not done")
    maker.MakeSolid()
    return maker.Shape()


def helical_rib_solid(radius, width, height, turns, pitch, sections=360):
    """Screw-swept rectangular rib as a ruled solid through rotated sections."""
    total = 2 * PI * turns
    k = pitch / (2 * PI)
    wires = []
    for i in range(sections + 1):
        theta = total * i / sections
        c, s = math.cos(theta), math.sin(theta)
        z = k * theta
        pts = []
        for r in (radius, radius + width):
            for zz in (z, z + height):
                pts.append((r * c, r * s, zz))
        # order around the rectangle: bottom-left, bottom-right, top-right, top-left
        corners = [pts[0], pts[2], pts[3], pts[1]]
        p = BRepBuilderAPI_MakePolygon()
        for pt in corners:
            p.Add(gp_Pnt(*pt))
        p.Close()
        wires.append(p.Wire())
    return loft_wires(wires)


def shape_volume_and_bbox(shape):
    return {
        "volume": volume(shape),
        "bbox": bbox(shape),
        "valid": is_valid(shape),
        "solids": solid_count(shape),
    }


def nearest_edge(shape, point, circular_only=False):
    target = gp_Pnt(*[float(v) for v in point])
    best = None
    best_d = float("inf")
    for edge in walk(shape, "edge"):
        try:
            c = BRepAdaptor_Curve(edge)
            if circular_only and not str(c.GetType()).endswith("Circle"):
                continue
            a, b = c.FirstParameter(), c.LastParameter()
            for i in range(9):
                t = a + (b - a) * i / 8.0
                d = target.Distance(c.Value(t))
                if d < best_d:
                    best_d = d
                    best = edge
        except Exception:
            continue
    if best is None or best_d > 2.0:
        raise RuntimeError(f"no edge near {point} (nearest {best_d})")
    return best


def face_plane_info(face):
    surf = BRepAdaptor_Surface(face)
    if surf.GetType() != GeomAbs_Plane:
        return None
    pl = surf.Plane()
    ax = pl.Axis()
    d = ax.Direction()
    n = [d.X(), d.Y(), d.Z()]
    if face.Orientation() == TopAbs_REVERSED:
        n = [-x for x in n]
    p = pl.Location()
    return [p.X(), p.Y(), p.Z()], n


def find_planar_face(shape, point, normal):
    target = [float(v) for v in point]
    want = [float(v) for v in normal]
    best = None
    best_dist = float("inf")
    for face in walk(shape, "face"):
        info = face_plane_info(face)
        if info is None:
            continue
        p0, n = info
        if sum(n[i] * want[i] for i in range(3)) < 0.999:
            continue
        dist = abs(sum((target[i] - p0[i]) * n[i] for i in range(3)))
        if dist < best_dist:
            best_dist = dist
            best = face
    if best is None or best_dist > 1e-2:
        raise RuntimeError("no matching planar face")
    return best


def make_helix_solid(R, r, turns, pitch, z0):
    total = 2 * PI * turns
    k = pitch / (2 * PI)
    steps = 48 * turns
    pts = []
    for i in range(steps + 1):
        t = total * i / steps
        pts.append((R * math.cos(t), R * math.sin(t), z0 + k * t))
    tangent = (0.0, R * total, k * total)
    return pipe_along(pts, r, pts[0], tangent)


def public_occt(case, outdir):
    p = case["params"]
    op = p["op"]
    out = Path(outdir)
    shape = read_file(p["file"])
    started = time.perf_counter()
    result = {"status": "answered"}
    def finish(made, measure_shape=None, with_step=True):
        if with_step:
            maybe_write_step(made, out / "part.step")
            if _WRITE_STEP:
                result["step"] = str(out / "part.step")
        result.update(shape_volume_and_bbox(measure_shape if measure_shape is not None else made))
        result["ms"] = (time.perf_counter() - started) * 1000.0
        return result, result["ms"]
    if op in ("open", "save"):
        return finish(shape)
    if op == "drill":
        d = [float(v) for v in p["direction"]]
        base = [float(p["point"][i]) - d[i] * 1.0 for i in range(3)]
        tool = BRepPrimAPI_MakeCylinder(
            gp_Ax2(gp_Pnt(*base), gp_Dir(*d)),
            float(p["diameter"]) / 2.0, float(p["thickness"]) + 2.0).Shape()
        made = boolean(shape, tool, "cut")
        return finish(made)
    if op == "slot":
        tool = BRepPrimAPI_MakeBox(gp_Pnt(*[float(v) for v in p["corner"]]),
                                   *[float(v) for v in p["size"]]).Shape()
        made = boolean(shape, tool, "cut")
        return finish(made)
    if op == "move_face":
        face = find_planar_face(shape, p["point"], p["normal"])
        n = [float(v) for v in p["normal"]]
        prism = BRepPrimAPI_MakePrism(face, gp_Vec(n[0], n[1], n[2])).Shape()
        made = boolean(shape, prism, "union")
        return finish(made)
    if op in ("round_edge", "round_rim"):
        edge = nearest_edge(shape, p["point"], circular_only=(op == "round_rim"))
        made = fillet(shape, [edge], "constant", 1.0)
        return finish(made)
    if op == "hollow":
        face = find_planar_face(shape, p["point"], p["normal"])
        from OCP.OCP.collections import List_TopoDS_Shape
        lst = List_TopoDS_Shape(); lst.Append(face)
        maker = BRepOffsetAPI_MakeThickSolid()
        maker.MakeThickSolidByJoin(shape, lst, -float(p.get("thickness", 1.0)), 1e-5,
                                   BRepOffset_Mode.BRepOffset_Skin, False, False, GeomAbs_Intersection)
        if not maker.IsDone():
            raise RuntimeError("shell not done")
        made = maker.Shape()
        if made.ShapeType() != 5:
            sols = walk(made, "solid")
            if sols:
                made = sols[0]
        return finish(made)
    if op == "mirror_unite":
        plane_point = gp_Pnt(*[float(v) for v in p["plane"]["point"]])
        plane_n = gp_Dir(*[float(v) for v in p["plane"]["normal"]])
        trsf = gp_Trsf()
        trsf.SetMirror(gp_Ax2(plane_point, plane_n))
        mirrored = BRepBuilderAPI_Transform(shape, trsf, True).Shape()
        fuse = BRepAlgoAPI_Fuse(shape, mirrored); fuse.Build()
        if not fuse.IsDone():
            raise RuntimeError("mirror union failed")
        made = fuse.Shape()
        return finish(made)
    if op == "section":
        length, _ = section_length(shape, p["plane"]["origin"], p["plane"]["normal"])
        result["status"] = "answered"
        result["section_lengths"] = [length]
        result["ms"] = (time.perf_counter() - started) * 1000.0
        return result, result["ms"]
    if op == "drawing":
        vis, hid = hidden_line_lengths(shape, p["direction"])
        result["status"] = "answered"
        result["visible"] = vis
        result["hidden"] = hid
        result["strokes"] = hidden_line_strokes(shape, p["direction"])
        result["ms"] = (time.perf_counter() - started) * 1000.0
        return result, result["ms"]
    raise ValueError("unknown public op " + op)


def hard_occt(case, outdir):
    kind = case["kind"]
    out = Path(outdir)
    started = time.perf_counter()
    result = {"status": "answered"}
    def finish(made):
        maybe_write_step(made, out / "part.step")
        if _WRITE_STEP:
            result["step"] = str(out / "part.step")
        result.update(shape_volume_and_bbox(made))
        result["ms"] = (time.perf_counter() - started) * 1000.0
        return result, result["ms"]
    if kind == "hard_corner_three_radii":
        shape = build_primitive({"type": "box", "size": [20, 20, 20]})
        edges = [nearest_edge(shape, [10, 0, 0]),
                 nearest_edge(shape, [0, 10, 0]),
                 nearest_edge(shape, [0, 0, 10])]
        maker = BRepFilletAPI_MakeFillet(shape)
        for radius, edge in zip((1.0, 2.0, 3.0), edges):
            maker.Add(radius, edge)
        maker.Build()
        if not maker.IsDone():
            raise RuntimeError("fillet not done")
        return finish(maker.Shape())
    if kind == "hard_hollow_rounded":
        shape = build_primitive({"type": "box", "size": [40, 30, 20]})
        edges = [nearest_edge(shape, pt) for pt in ([0, 0, 10], [40, 0, 10], [0, 30, 10], [40, 30, 10])]
        shape = as_solid(fillet(shape, edges, "constant", 2.0))
        face = find_planar_face(shape, [20, 15, 20], [0, 0, 1])
        from OCP.OCP.collections import List_TopoDS_Shape
        lst = List_TopoDS_Shape(); lst.Append(face)
        maker = BRepOffsetAPI_MakeThickSolid()
        maker.MakeThickSolidByJoin(shape, lst, -1.5, 1e-5, BRepOffset_Mode.BRepOffset_Skin,
                                   False, False, GeomAbs_Arc)
        if not maker.IsDone():
            raise RuntimeError("shell not done")
        made = maker.Shape()
        if made.ShapeType() != 5:
            sols = walk(made, "solid")
            if sols:
                made = sols[0]
        return finish(made)
    if kind == "hard_draft_after_round":
        shape = build_primitive({"type": "box", "size": [30, 20, 10]})
        shape = as_solid(fillet(shape, [nearest_edge(shape, [15, 0, 10])], "constant", 2.0))
        face = find_planar_face(shape, [15, 20, 5], [0, 1, 0])
        maker = BRepOffsetAPI_DraftAngle(shape)
        maker.Add(face, gp_Dir(0, 0, 1), math.radians(5.0),
                  gp_Pln(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), True)
        maker.Build()
        if not maker.IsDone():
            raise RuntimeError("draft not done")
        return finish(maker.Shape())
    if kind == "hard_freeform_hole_round":
        ctrl = [(20.0, 0.0), (20.0, 10.0), (0.0, 10.0), (0.0, 0.0)]
        bez = make_bezier_edge(ctrl)
        bottom = BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, 0), gp_Pnt(20, 0, 0)).Edge()
        wire = BRepBuilderAPI_MakeWire(bottom, bez).Wire()
        face = BRepBuilderAPI_MakeFace(wire).Face()
        shape = BRepPrimAPI_MakePrism(face, gp_Vec(0, 0, 10)).Shape()
        tool = build_primitive({"type": "cylinder", "radius": 2.0, "height": 12.0,
                                "base": [10, 3, -1]})
        shape = boolean(shape, tool, "cut")
        shape = fillet(shape, [nearest_edge(shape, [0, 0, 5])], "constant", 1.0)
        return finish(shape)
    if kind == "hard_spring_plate":
        shape = build_primitive({"type": "box", "size": [60, 60, 4], "base": [-30, -30, 0]})
        tool = build_primitive({"type": "cylinder", "radius": 11.0, "height": 6.0,
                                "base": [0, 0, -1]})
        plate = boolean(shape, tool, "cut")
        spring = make_helix_solid(8.0, 1.5, 4, 4.0, -6.0)
        fuse = BRepAlgoAPI_Fuse(plate, spring); fuse.Build()
        if not fuse.IsDone():
            raise RuntimeError("spring union failed")
        return finish(fuse.Shape())
    raise ValueError(kind)


def run_case(spec, outdir):
    """Execute one capability/timing case spec. Returns (result, seconds)."""
    global _WRITE_STEP
    _WRITE_STEP = bool(spec.get("_export_step", True))
    kind = spec["kind"]
    p = spec.get("params", {})
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    started = time.perf_counter()
    if kind == "public_op":
        return public_occt(spec, outdir)
    if kind.startswith("hard_"):
        return hard_occt(spec, outdir)
    result = {"status": "answered"}

    if kind == "open_file":
        src = p["source"]
        t0 = time.perf_counter()
        shape = read_file(src)
        open_ms = (time.perf_counter() - t0) * 1000.0
        result["open_ms"] = open_ms
        result.update(shape_volume_and_bbox(shape))
        maybe_write_step(shape, out / "opened.step")
        result["step"] = str(out / "opened.step")
        result["ms"] = (time.perf_counter() - started) * 1000.0
        return result, result["ms"]

    if kind == "open_timer":
        src = p["source"]
        t0 = time.perf_counter()
        shape = read_file(src)
        open_ms = (time.perf_counter() - t0) * 1000.0
        result["open_ms"] = open_ms
        result["ms"] = open_ms
        result["solids"] = solid_count(shape)
        return result, open_ms

    if kind in ("export_files", "weight", "save"):
        solid = p["solid"]
        shape = build_primitive(solid)
        if kind == "weight":
            result["volume"] = volume(shape)
            result["error_bound"] = None
            result["valid"] = is_valid(shape)
            result["solids"] = solid_count(shape)
            maybe_write_step(shape, out / "part.step")
            if _WRITE_STEP:
                result["step"] = str(out / "part.step")
        elif kind == "save":
            fmt = p.get("format", "step")
            if fmt == "step":
                maybe_write_step(shape, out / "part.step")
                if _WRITE_STEP:
                    result["step"] = str(out / "part.step")
            else:
                write_iges(shape, out / "part.igs")
                result["igs"] = str(out / "part.igs")
            result.update(shape_volume_and_bbox(shape))
        else:
            maybe_write_step(shape, out / "part.step")
            write_iges(shape, out / "part.igs")
            result["step"] = str(out / "part.step")
            result["igs"] = str(out / "part.igs")
            result.update(shape_volume_and_bbox(shape))
        result["ms"] = (time.perf_counter() - started) * 1000.0
        return result, result["ms"]

    if kind == "loose_edit":
        shape = read_file(p["file"])
        if p["op"] == "cylinder_cut":
            if "pose" in p:
                # Build a posed cylinder from a rotation quaternion.
                r = p["radius"]; h = p["height"]
                tool = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), float(r), float(h)).Shape()
                q = p["pose"]["rotation"]
                w, x, y, z = [float(v) for v in q]
                n = math.sqrt(w*w + x*x + y*y + z*z)
                w, x, y, z = w/n, x/n, y/n, z/n
                tr = gp_Trsf()
                from OCP.gp import gp_Quaternion
                tr.SetRotation(gp_Quaternion(x, y, z, w))
                tr.SetTranslationPart(gp_Vec(*[float(v) for v in p["pose"]["translation"]]))
                tool = BRepBuilderAPI_Transform(tool, tr, True).Shape()
            else:
                tool = build_primitive({"type": "cylinder", "radius": p["radius"],
                                        "height": p["height"], "base": p["base"], "axis": p["axis"]})
            shape = boolean(shape, tool, "cut")
        elif p["op"] == "box_cut":
            tool = build_primitive({"type": "box", "size": p["size"], "translation": p["translation"]})
            shape = boolean(shape, tool, "cut")
        else:
            raise ValueError(p["op"])
        maybe_write_step(shape, out / "part.step")
        result["step"] = str(out / "part.step")
        result.update(shape_volume_and_bbox(shape))
        result["ms"] = (time.perf_counter() - started) * 1000.0
        return result, result["ms"]

    if kind == "move_face":
        shape = read_file(p["file"])
        point = p["point"]
        normal = [float(v) for v in p["normal"]]
        target = None
        for face in walk(shape, "face"):
            surf = BRepAdaptor_Surface(face)
            if surf.GetType() != GeomAbs_Plane:
                continue
            plane = surf.Plane()
            d = (plane.Axis().Direction().X(), plane.Axis().Direction().Y(), plane.Axis().Direction().Z())
            if sum(a * b for a, b in zip(d, normal)) < 0.999:
                continue
            v = BRepBuilderAPI_MakeVertex(gp_Pnt(*point)).Vertex()
            if BRepExtrema_DistShapeShape(v, face).Value() < 1e-3:
                target = face
                break
        if target is None:
            raise RuntimeError("face not found")
        solids = walk(shape, "solid")
        solid = solids[0]
        maker = BRepOffset_MakeOffset()
        maker.Initialize(solid, 0.0, 1e-5, BRepOffset_Mode.BRepOffset_Skin, True, False, GeomAbs_Intersection)
        maker.SetOffsetOnFace(target, float(p["by"]))
        maker.MakeOffsetShape()
        if not maker.IsDone():
            raise RuntimeError("move face not done")
        made = maker.Shape()
        maybe_write_step(made, out / "part.step")
        result["step"] = str(out / "part.step")
        result.update(shape_volume_and_bbox(made))
        result["ms"] = (time.perf_counter() - started) * 1000.0
        return result, result["ms"]

    if kind == "boolean_cut":
        shape = build_primitive(p["base"])
        tool = build_primitive(p["tool"])
        shape = boolean(shape, tool, "cut")
        maybe_write_step(shape, out / "part.step")
        result["step"] = str(out / "part.step")
        result.update(shape_volume_and_bbox(shape))
        result["ms"] = (time.perf_counter() - started) * 1000.0
        return result, result["ms"]

    if kind == "boolean_union":
        shape = boolean(build_primitive(p["a"]), build_primitive(p["b"]), "union")
        maybe_write_step(shape, out / "part.step")
        result["step"] = str(out / "part.step")
        result.update(shape_volume_and_bbox(shape))
        result["ms"] = (time.perf_counter() - started) * 1000.0
        return result, result["ms"]

    if kind == "hole":
        shape = build_primitive(p["base"])
        for hole in p["holes"]:
            depth = hole["depth"]
            direction = hole.get("direction", [0, 0, -1])
            base = hole["position"]
            if depth == "through":
                h = 100.0
                # Put the cylinder far enough above to cross the whole part.
                base = [base[i] - direction[i] * 50.0 for i in range(3)]
            else:
                h = float(depth)
            tool = build_primitive({"type": "cylinder", "radius": hole["diameter"] / 2.0,
                                    "height": h, "base": base, "axis": direction})
            shape = boolean(shape, tool, "cut")
        maybe_write_step(shape, out / "part.step")
        result["step"] = str(out / "part.step")
        result.update(shape_volume_and_bbox(shape))
        result["ms"] = (time.perf_counter() - started) * 1000.0
        return result, result["ms"]

    if kind == "fillet":
        base_spec = p["base"]
        if base_spec == "l_block":
            base_spec = {"type": "box", "size": [20, 20, 5]}
            shape = build_primitive(base_spec)
            shape = boolean(shape, build_primitive({"type": "box", "size": [20, 5, 10]}), "union")
        else:
            shape = build_primitive(base_spec)
        mode = p.get("mode", "constant")
        if mode == "g2":
            result["status"] = "not_expressible"
            result["reason"] = "OpenCASCADE's fillet has circular sections; no G2 edge blend command"
            result["ms"] = (time.perf_counter() - started) * 1000.0
            return result, result["ms"]
        steps = p.get("steps") or [{"edges": p["edges"], "radius": p["radius"]}]
        for step in steps:
            if step["edges"] == "all":
                edges = walk(shape, "edge")
            else:
                midpoints = [e["midpoint"] for e in step["edges"] if "midpoint" in e]
                kinds = [e for e in step["edges"] if "kind" in e]
                edges = []
                if midpoints:
                    edges += find_edges_by_midpoint(shape, midpoints)
                for spec_e in kinds:
                    kind_name = spec_e["kind"]
                    kwargs = {k: v for k, v in spec_e.items() if k != "kind"}
                    edges += find_edges_by_axes(shape, kind_name, **kwargs)
            shape = fillet(shape, edges, p["mode"] if "mode" in p else "constant", step["radius"])
        maybe_write_step(shape, out / "part.step")
        result["step"] = str(out / "part.step")
        result.update(shape_volume_and_bbox(shape))
        result["ms"] = (time.perf_counter() - started) * 1000.0
        return result, result["ms"]

    if kind == "shell":
        shape = build_primitive(p["base"])
        thickness = float(p["thickness"])
        open_faces = []
        base = p["base"]
        for face in walk(shape, "face"):
            surf = BRepAdaptor_Surface(face)
            if surf.GetType() != GeomAbs_Plane:
                continue
            pl = surf.Plane()
            d = pl.Axis().Direction()
            loc = pl.Location()
            if base["type"] == "box":
                size = base["size"]
                for open_name in p["open"]:
                    if open_name == "top" and abs(d.Z() - 1) < 1e-6 and abs(loc.Z() - size[2]) < 1e-4:
                        open_faces.append(face)
                    if open_name == "x_max" and abs(d.X() - 1) < 1e-6 and abs(loc.X() - size[0]) < 1e-4:
                        open_faces.append(face)
            elif base["type"] == "cylinder":
                if "top" in p["open"] and abs(d.Z() - 1) < 1e-6 and abs(loc.Z() - base["height"]) < 1e-4:
                    open_faces.append(face)
        if not open_faces:
            raise RuntimeError("no open face found")
        from OCP.OCP.collections import List_TopoDS_Shape
        lst = List_TopoDS_Shape()
        for face in open_faces:
            lst.Append(face)
        maker = BRepOffsetAPI_MakeThickSolid()
        maker.MakeThickSolidByJoin(shape, lst, -thickness, 1e-5, BRepOffset_Mode.BRepOffset_Skin,
                                   False, False, GeomAbs_Arc)
        if not maker.IsDone():
            raise RuntimeError("shell not done")
        made = maker.Shape()
        # Ensure a solid
        if made.ShapeType() != 5:  # TopAbs_SOLID == 5 (enum int)
            solids = walk(made, "solid")
            if solids:
                made = solids[0]
        maybe_write_step(made, out / "part.step")
        result["step"] = str(out / "part.step")
        result.update(shape_volume_and_bbox(made))
        result["ms"] = (time.perf_counter() - started) * 1000.0
        return result, result["ms"]

    if kind == "thicken":
        face = mesh_face_box(p["width"], p["height"], "xy")
        made = BRepPrimAPI_MakePrism(face, gp_Vec(0, 0, float(p["thickness"]))).Shape()
        maybe_write_step(made, out / "part.step")
        result["step"] = str(out / "part.step")
        result.update(shape_volume_and_bbox(made))
        result["ms"] = (time.perf_counter() - started) * 1000.0
        return result, result["ms"]

    if kind == "taper":
        h = float(p["height"])
        deg = float(p["angle"]) * (-1.0 if p["outward"] else 1.0)
        if p["profile"] == "rect":
            w, d = [float(v) for v in p["size"]]
            off = h * math.tan(math.radians(deg))
            w2, d2 = w - 2 * off, d - 2 * off
            w1 = make_rect_wire(w, d, 0.0)
            w2w = make_rect_wire(w2, d2, h)
            made = loft_wires([w1, w2w])
        else:
            r = float(p["radius"])
            r2 = r - h * math.tan(math.radians(deg))
            made = BRepPrimAPI_MakeCone(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), r, r2, h).Shape()
        maybe_write_step(made, out / "part.step")
        result["step"] = str(out / "part.step")
        result.update(shape_volume_and_bbox(made))
        result["ms"] = (time.perf_counter() - started) * 1000.0
        return result, result["ms"]

    if kind == "loft":
        wires = []
        for sec in p["sections"]:
            if sec["type"] == "circle":
                wires.append(make_circle_wire(sec["radius"], sec["z"]))
            elif sec["type"] == "rect":
                wires.append(make_rect_wire(sec["size"][0], sec["size"][1], sec["z"]))
        made = loft_wires(wires)
        maybe_write_step(made, out / "part.step")
        result["step"] = str(out / "part.step")
        result.update(shape_volume_and_bbox(made))
        result["ms"] = (time.perf_counter() - started) * 1000.0
        return result, result["ms"]

    if kind == "sweep_line":
        w, d = [float(v) for v in p["size"]]
        face = BRepBuilderAPI_MakeFace(make_rect_wire(w, d, 0.0)).Face()
        made = BRepPrimAPI_MakePrism(face, gp_Vec(0, 0, float(p["length"]))).Shape()
        maybe_write_step(made, out / "part.step")
        result["step"] = str(out / "part.step")
        result.update(shape_volume_and_bbox(made))
        result["ms"] = (time.perf_counter() - started) * 1000.0
        return result, result["ms"]

    if kind == "sweep_arc":
        R = float(p["arc_radius"]); w = float(p["width"]); h = float(p["height"])
        ang = math.radians(float(p["angle_deg"]))
        path_pts = []
        steps = 64
        for i in range(steps + 1):
            t = ang * i / steps
            path_pts.append((R * math.cos(t), R * math.sin(t), 0.0))
        curve = smooth_interp(path_pts)
        edge = BRepBuilderAPI_MakeEdge(curve).Edge()
        spine = BRepBuilderAPI_MakeWire(edge).Wire()
        pg = BRepBuilderAPI_MakePolygon()
        pg.Add(gp_Pnt(R - w / 2, 0, -h / 2))
        pg.Add(gp_Pnt(R + w / 2, 0, -h / 2))
        pg.Add(gp_Pnt(R + w / 2, 0, h / 2))
        pg.Add(gp_Pnt(R - w / 2, 0, h / 2))
        pg.Close()
        prof = pg.Wire()
        maker = BRepOffsetAPI_MakePipeShell(spine)
        maker.SetMode(False)
        maker.Add(prof, False, False)
        maker.Build()
        if not maker.IsDone():
            raise RuntimeError("sweep not done")
        maker.MakeSolid()
        made = maker.Shape()
        maybe_write_step(made, out / "part.step")
        result["step"] = str(out / "part.step")
        result.update(shape_volume_and_bbox(made))
        result["ms"] = (time.perf_counter() - started) * 1000.0
        return result, result["ms"]

    if kind == "spring":
        R = float(p["radius"])
        r = float(p["wire_radius"])
        turns = int(p["turns"])
        pitch = float(p["pitch"])
        total = 2 * PI * turns
        k = pitch / (2 * PI)
        steps = 48 * turns
        pts = []
        for i in range(steps + 1):
            t = total * i / steps
            pts.append((R * math.cos(t), R * math.sin(t), k * t))
        tangent = (0.0, R * total, k * total)
        made = pipe_along(pts, r, pts[0], tangent)
        maybe_write_step(made, out / "part.step")
        result["step"] = str(out / "part.step")
        result.update(shape_volume_and_bbox(made))
        result["ms"] = (time.perf_counter() - started) * 1000.0
        return result, result["ms"]

    if kind == "helix_rib":
        made = helical_rib_solid(p["radius"], p["width"], p["height"], int(p["turns"]), p["pitch"])
        maybe_write_step(made, out / "part.step")
        result["step"] = str(out / "part.step")
        result.update(shape_volume_and_bbox(made))
        result["ms"] = (time.perf_counter() - started) * 1000.0
        return result, result["ms"]

    if kind == "freeform_extrude":
        if p["variant"] == 1:
            ctrl = [(20.0, 0.0), (20.0, 10.0), (0.0, 10.0), (0.0, 0.0)]
        elif p["variant"] == 2:
            ctrl = [(20.0, 0.0), (20.0, 15.0), (0.0, 15.0), (0.0, 0.0)]
        else:
            ctrl = [(20.0, 0.0), (10.0, 12.0), (0.0, 0.0)]
        bez = make_bezier_edge(ctrl)
        bottom = BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, 0), gp_Pnt(20, 0, 0)).Edge()
        wire = BRepBuilderAPI_MakeWire(bottom, bez).Wire()
        face = BRepBuilderAPI_MakeFace(wire).Face()
        made = BRepPrimAPI_MakePrism(face, gp_Vec(0, 0, float(p["height"]))).Shape()
        maybe_write_step(made, out / "part.step")
        result["step"] = str(out / "part.step")
        result.update(shape_volume_and_bbox(made))
        result["ms"] = (time.perf_counter() - started) * 1000.0
        return result, result["ms"]

    if kind == "freeform_ellipse_loft":
        wires = [make_ellipse_wire(sec["semi_a"], sec["semi_b"], sec["z"]) for sec in p["sections"]]
        made = loft_wires(wires)
        maybe_write_step(made, out / "part.step")
        result["step"] = str(out / "part.step")
        result.update(shape_volume_and_bbox(made))
        result["ms"] = (time.perf_counter() - started) * 1000.0
        return result, result["ms"]

    if kind == "freeform_bezier_loft":
        sc = float(p["scale"]); h = float(p["height"])
        wires = []
        for scale, z in ((1.0, 0.0), (sc, h)):
            bottom = BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, z),
                                             gp_Pnt(20 * scale, 0, z)).Edge()
            arr = TColgp_Array1OfPnt(1, 4)
            arr.SetValue(1, gp_Pnt(20 * scale, 0, z))
            arr.SetValue(2, gp_Pnt(20 * scale, 10 * scale, z))
            arr.SetValue(3, gp_Pnt(0, 10 * scale, z))
            arr.SetValue(4, gp_Pnt(0, 0, z))
            bez = BRepBuilderAPI_MakeEdge(Geom_BezierCurve(arr)).Edge()
            wires.append(BRepBuilderAPI_MakeWire(bottom, bez).Wire())
        made = loft_wires(wires)
        maybe_write_step(made, out / "part.step")
        result["step"] = str(out / "part.step")
        result.update(shape_volume_and_bbox(made))
        result["ms"] = (time.perf_counter() - started) * 1000.0
        return result, result["ms"]

    if kind == "section":
        shape = build_primitive(p["base"])
        lengths = []
        for plane in p["planes"]:
            length, edges = section_length(shape, plane["origin"], plane["normal"])
            lengths.append(length)
        result["section_lengths"] = lengths
        result["ms"] = (time.perf_counter() - started) * 1000.0
        result["valid"] = is_valid(shape)
        return result, result["ms"]

    if kind == "drawing":
        shape = build_primitive(p["base"])
        vis, hid = hidden_line_lengths(shape, p["direction"])
        result["visible"] = vis
        result["hidden"] = hid
        result["strokes"] = hidden_line_strokes(shape, p["direction"])
        result["ms"] = (time.perf_counter() - started) * 1000.0
        result["valid"] = is_valid(shape)
        return result, result["ms"]

    if kind == "edit20":
        def edited_shape(width):
            shape = build_primitive({"type": "box", "size": [width, 40, 10],
                                     "translation": [-width / 2.0, -20, 0]})
            for i in range(6):
                for j in range(3):
                    x = -25 + 10 * i
                    y = -10 + 10 * j
                    tool = build_primitive({"type": "cylinder", "radius": 2,
                                            "height": 12, "base": [x, y, -1]})
                    shape = boolean(shape, tool, "cut")
            return shape
        started_edit = time.perf_counter()
        made = edited_shape(p["edited_width"])
        edit_ms = (time.perf_counter() - started_edit) * 1000.0
        result["edit_ms"] = edit_ms
        result["ms"] = edit_ms
        result["volume"] = volume(made)
        return result, edit_ms

    if kind in ("twist", "bend"):
        result["status"] = "not_expressible"
        result["reason"] = "OpenCASCADE has no bend or twist command; use a fitted deformation"
        result["ms"] = (time.perf_counter() - started) * 1000.0
        return result, result["ms"]

    if kind == "edit20":
        raise ValueError("edit20 handled by measure.py")

    raise ValueError(f"unknown case kind {kind}")


def main():
    if len(sys.argv) < 3:
        print("usage: occt_runner.py SPEC.json OUTDIR", file=sys.stderr)
        sys.exit(2)
    spec = json.loads(Path(sys.argv[1]).read_text())
    try:
        result, ms = run_case(spec, sys.argv[2])
    except Exception as error:
        result = {"status": "failed", "error": f"{type(error).__name__}: {error}"}
        ms = 0.0
    result["runner_ms"] = ms
    print(json.dumps(result))


if __name__ == "__main__":
    main()
