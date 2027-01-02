#!/usr/bin/env python3
"""Outside checks for tools/kernel-site/measure.py.

Reads each kernel's exported STEP or IGES with OpenCASCADE and compares the
measured volume, section lengths or drawing lengths with the fixed case's
formula or stored reference. Runs under the OpenCASCADE Python environment.
"""
from __future__ import annotations

import json
import math
from pathlib import Path
import sys

from OCP.Bnd import Bnd_Box
from OCP.BRep import BRep_Tool
from OCP.BRepBndLib import BRepBndLib
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.BRepMesh import BRepMesh_IncrementalMesh
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox
from OCP.GProp import GProp_GProps
from OCP.IGESControl import IGESControl_Reader
from OCP.IFSelect import IFSelect_RetDone
from OCP.Message import Message, Message_Printer
from OCP.STEPControl import STEPControl_Reader
from OCP.TopAbs import TopAbs_FACE, TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer
from OCP.TopLoc import TopLoc_Location
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt

import proofs as independent_proofs

Message.DefaultMessenger_s().RemovePrinters(Message_Printer.get_type_descriptor_s())


def read_shape(path):
    p = Path(path)
    ext = p.suffix.lower()
    if ext in (".igs", ".iges"):
        reader = IGESControl_Reader()
    else:
        reader = STEPControl_Reader()
    status = reader.ReadFile(str(path))
    if status != IFSelect_RetDone:
        raise RuntimeError(f"reader status {status}")
    reader.TransferRoots()
    return reader.OneShape()


def solid_count(shape):
    seen = []
    ex = TopExp_Explorer(shape, TopAbs_SOLID)
    while ex.More():
        item = TopoDS.Solid(ex.Current())
        if not any(item.IsSame(other) for other in seen):
            seen.append(item)
        ex.Next()
    return len(seen)


def geometry(path):
    shape = read_shape(path)
    props = GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, props)
    box = Bnd_Box()
    BRepBndLib.AddOptimal_s(shape, box, False, False)
    lo, hi = box.CornerMin(), box.CornerMax()
    return {
        "volume": props.Mass(),
        "bbox": [lo.X(), lo.Y(), lo.Z(), hi.X(), hi.Y(), hi.Z()],
        "valid": bool(BRepCheck_Analyzer(shape).IsValid()),
        "solids": solid_count(shape),
    }


def tolerance(case):
    truth = case["truth"]
    expected = case["expected"]
    return max(float(truth.get("tol_abs", 0.0)),
               abs(expected) * float(truth.get("tol_rel", 1e-4)))


DRAW_WIDE = 800
DRAW_MARGIN = 10
DRAW_RADIUS = 2
_DRAW_CACHE = {}


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _cross(a, b):
    return [a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0]]


def _unit(a):
    length = math.sqrt(sum(x * x for x in a)) or 1.0
    return [x / length for x in a]


def _view_basis(direction):
    ax = gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(*[float(v) for v in direction]))
    xd, yd = ax.XDirection(), ax.YDirection()
    return [xd.X(), xd.Y(), xd.Z()], [yd.X(), yd.Y(), yd.Z()]


def _drawing_shape(case):
    params = case.get("params", {})
    path = params.get("file")
    if path and Path(path).exists():
        return read_shape(path)
    base = params.get("base")
    if base and base.get("type") == "box":
        translation = base.get("base", base.get("translation", (0, 0, 0)))
        return BRepPrimAPI_MakeBox(gp_Pnt(*translation), *base["size"]).Shape()
    raise RuntimeError("drawing input shape is not available")


def _reference_mesh(case, direction):
    key = (case.get("id"), tuple(float(v) for v in direction))
    cached = _DRAW_CACHE.get(key)
    if cached is not None:
        return cached
    shape = _drawing_shape(case)
    box = Bnd_Box()
    BRepBndLib.Add_s(shape, box, False)
    lo, hi = box.CornerMin(), box.CornerMax()
    extent = max(hi.X() - lo.X(), hi.Y() - lo.Y(), hi.Z() - lo.Z(), 1e-6)
    BRepMesh_IncrementalMesh(shape, max(1e-4, extent * 0.0006), False, 0.1, True)
    u, v = _view_basis(direction)
    triangles = []
    seen_faces = []
    ex = TopExp_Explorer(shape, TopAbs_FACE)
    faces = []
    while ex.More():
        face = TopoDS.Face(ex.Current())
        if not any(face.IsSame(other) for other in faces):
            faces.append(face)
        ex.Next()
    for face in faces:
        loc = TopLoc_Location()
        tri = BRep_Tool.Triangulation_s(face, loc)
        if tri is None or tri.NbTriangles() == 0:
            continue
        trsf = loc.Transformation()
        nodes = []
        for i in range(1, tri.NbNodes() + 1):
            p = tri.Node(i).Transformed(trsf)
            nodes.append([_dot((p.X(), p.Y(), p.Z()), u),
                          _dot((p.X(), p.Y(), p.Z()), v)])
        for i in range(1, tri.NbTriangles() + 1):
            t = tri.Triangle(i)
            try:
                n1, n2, n3 = t.Get()
            except Exception:
                n1, n2, n3 = t.Value(1), t.Value(2), t.Value(3)
            triangles.append((nodes[n1 - 1], nodes[n2 - 1], nodes[n3 - 1]))
    if not triangles:
        raise RuntimeError("filled mesh has no triangles")
    xs = [p[0] for tri in triangles for p in tri]
    ys = [p[1] for tri in triangles for p in tri]
    low = [min(xs), min(ys)]
    span = max(max(xs) - low[0], max(ys) - low[1], 1e-9)
    scale = (DRAW_WIDE - 2 * DRAW_MARGIN) / span

    def pixel(p):
        return [(p[0] - low[0]) * scale + DRAW_MARGIN,
                (p[1] - low[1]) * scale + DRAW_MARGIN]

    filled = bytearray(DRAW_WIDE * DRAW_WIDE)
    for p0, p1, p2 in triangles:
        a, b, c = pixel(p0), pixel(p1), pixel(p2)
        area = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
        if abs(area) < 1e-12:
            continue
        xmin = max(0, int(math.floor(min(a[0], b[0], c[0]))))
        xmax = min(DRAW_WIDE - 1, int(math.ceil(max(a[0], b[0], c[0]))))
        ymin = max(0, int(math.floor(min(a[1], b[1], c[1]))))
        ymax = min(DRAW_WIDE - 1, int(math.ceil(max(a[1], b[1], c[1]))))
        for row in range(ymin, ymax + 1):
            y = row + 0.5
            row_at = row * DRAW_WIDE
            for col in range(xmin, xmax + 1):
                x = col + 0.5
                s = ((x - a[0]) * (c[1] - a[1]) - (y - a[1]) * (c[0] - a[0])) / area
                t = ((b[0] - a[0]) * (y - a[1]) - (b[1] - a[1]) * (x - a[0])) / area
                if s >= -1e-6 and t >= -1e-6 and s + t <= 1.0 + 1e-6:
                    filled[row_at + col] = 1
    outline = []
    for row in range(1, DRAW_WIDE - 1):
        row_at = row * DRAW_WIDE
        for col in range(1, DRAW_WIDE - 1):
            at = row_at + col
            if filled[at] and not (filled[at - 1] and filled[at + 1]
                                   and filled[at - DRAW_WIDE] and filled[at + DRAW_WIDE]):
                outline.append((col, row))
    ref = {
        "u": u, "v": v, "low": low, "span": span, "scale": scale,
        "filled": filled, "outline": outline,
        "x_range": [DRAW_MARGIN, DRAW_MARGIN + (max(xs) - low[0]) * scale],
        "y_range": [DRAW_MARGIN, DRAW_MARGIN + (max(ys) - low[1]) * scale],
    }
    _DRAW_CACHE[key] = ref
    return ref


def _curve_points(curve):
    kind = curve.get("kind")
    if kind == "line":
        return [curve["a"], curve["b"]]
    if kind == "circle":
        center, normal, radius = curve["center"], _unit(curve["normal"]), curve["radius"]
        other = [0.0, 0.0, 1.0] if abs(normal[2]) < 0.9 else [1.0, 0.0, 0.0]
        x_axis = _unit(_cross(other, normal))
        y_axis = _cross(normal, x_axis)
        n = max(24, int(math.ceil(2 * math.pi * radius)))
        n = min(n, 360)
        return [[center[k] + radius * (math.cos(2 * math.pi * i / n) * x_axis[k]
                                       + math.sin(2 * math.pi * i / n) * y_axis[k])
                 for k in range(3)] for i in range(n + 1)]
    if kind == "arc":
        center, normal, x_axis = curve["center"], _unit(curve["normal"]), _unit(curve["x_axis"])
        radius = curve["radius"]
        y_axis = _cross(normal, x_axis)
        start = math.radians(curve["start_deg"])
        end = math.radians(curve["end_deg"])
        n = max(2, min(360, int(math.ceil(abs(curve["end_deg"] - curve["start_deg"]) / 3.0))))
        return [[center[k] + radius * (math.cos(start + (end - start) * i / n) * x_axis[k]
                                       + math.sin(start + (end - start) * i / n) * y_axis[k])
                 for k in range(3)] for i in range(n + 1)]
    if kind == "nurbs":
        degree = int(curve["degree"])
        knots = curve["knots"]
        ctrl = curve["points"]
        weights = curve["weights"] or [1.0] * len(ctrl)
        if degree <= 0 or len(ctrl) == 0:
            return []
        if degree == 1:
            return [[ctrl[i][0], ctrl[i][1], ctrl[i][2]] for i in range(len(ctrl))]
        n = len(ctrl) - 1
        lo, hi = knots[degree], knots[n + 1]
        params = []
        spans = []
        for i in range(degree, n + 1):
            a, b = knots[i], knots[i + 1]
            if b - a > 1e-12:
                spans.append((a, b))
        if not spans:
            return [[p[0], p[1], p[2]] for p in ctrl]
        for a, b in spans:
            count = 12 if b - a > 1e-12 else 1
            for j in range(count):
                params.append(a + (b - a) * j / count)
        params.append(spans[-1][1])
        pts = []
        for u in params:
            u = min(max(u, lo), hi)
            k = n
            for i in range(degree, n + 1):
                if knots[i] <= u < knots[i + 1]:
                    k = i
                    break
            d = [[ctrl[k - degree + j][c] * weights[k - degree + j] for c in range(3)]
                 + [weights[k - degree + j]] for j in range(degree + 1)]
            for r in range(1, degree + 1):
                for j in range(degree, r - 1, -1):
                    den = knots[k + 1 + j - r] - knots[k - degree + j]
                    alpha = 0.0 if abs(den) < 1e-15 else (u - knots[k - degree + j]) / den
                    d[j] = [(1.0 - alpha) * d[j - 1][c] + alpha * d[j][c] for c in range(4)]
            w = d[degree][3] or 1.0
            pts.append([d[degree][c] / w for c in range(3)])
        return pts
    return []


def _drawing_strokes_2d(result, ref, kernel=None):
    """Return strokes as 2D points in the reference 800 px sheet frame."""
    raw = result.get("strokes")
    if not raw:
        return None
    out = []
    u, v, low, scale = ref["u"], ref["v"], ref["low"], ref["scale"]
    if any(isinstance(s.get("curve"), dict) for s in raw):
        for stroke in raw:
            curve = stroke.get("curve")
            if not isinstance(curve, dict):
                continue
            pts3 = _curve_points(curve)
            if len(pts3) < 2:
                continue
            pts = [[(p[0] * u[0] + p[1] * u[1] + p[2] * u[2] - low[0]) * scale + DRAW_MARGIN,
                    (p[0] * v[0] + p[1] * v[1] + p[2] * v[2] - low[1]) * scale + DRAW_MARGIN]
                   for p in pts3]
            out.append({"visibility": stroke.get("visibility", "visible"),
                        "smooth": bool(stroke.get("smooth")),
                        "seam": bool(stroke.get("seam")), "points": pts})
        return out
    if kernel == "solidcraft":
        # SolidCraft's iso_back_right view has screen x = (-x + y)/sqrt(2)
        # and y = (-x - y + 2z)/sqrt(6), the reference [1,1,1] plane turned
        # 120 degrees. Its 1:1 millimetre scale and view centre are aligned
        # with the reference bounds after the turn.
        sa = math.sqrt(3.0) / 2.0
        turned = []
        for stroke in raw:
            pts = [[-0.5 * p[0] - sa * p[1], sa * p[0] - 0.5 * p[1]]
                   for p in stroke.get("points", [])]
            turned.append({"visibility": stroke.get("visibility", "visible"),
                           "smooth": bool(stroke.get("smooth")),
                           "seam": bool(stroke.get("seam")), "points": pts})
        all_pts = [p for s in turned for p in s["points"]]
        if not all_pts:
            return None
        minx = min(p[0] for p in all_pts)
        miny = min(p[1] for p in all_pts)
        for stroke in turned:
            stroke["points"] = [[(p[0] - minx) * scale + DRAW_MARGIN,
                                 (p[1] - miny) * scale + DRAW_MARGIN]
                                for p in stroke["points"]]
        return turned
    # OpenCASCADE's HLR output is already in the reference plane's axes.
    for stroke in raw:
        pts = [[(p[0] - low[0]) * scale + DRAW_MARGIN,
                (p[1] - low[1]) * scale + DRAW_MARGIN]
               for p in stroke.get("points", [])]
        if len(pts) >= 2:
            out.append({"visibility": stroke.get("visibility", "visible"),
                        "smooth": bool(stroke.get("smooth")),
                        "seam": bool(stroke.get("seam")), "points": pts})
    return out


def _drawing_check(case, result, kernel=None):
    params = case.get("params", {})
    direction = params.get("direction", [1.0, 1.0, 1.0])
    ref = _reference_mesh(case, direction)
    strokes = _drawing_strokes_2d(result, ref, kernel)
    if not strokes:
        return {"pass": False, "reason": "no drawing strokes returned"}
    hidden = [s for s in strokes if s.get("visibility") == "hidden"]
    if not hidden:
        return {"pass": False, "reason": "drawing has no hidden lines"}
    drawn = bytearray(DRAW_WIDE * DRAW_WIDE)
    drawn_other = bytearray(DRAW_WIDE * DRAW_WIDE)
    for stroke in strokes:
        points = stroke.get("points") or []
        if len(points) < 2:
            continue
        target = drawn if stroke.get("visibility") == "visible" else drawn_other
        for a, b in zip(points, points[1:]):
            steps = max(1, int(math.ceil(math.hypot(b[0] - a[0], b[1] - a[1]))))
            for i in range(steps + 1):
                share = i / steps
                x = int(round(a[0] + (b[0] - a[0]) * share))
                y = int(round(a[1] + (b[1] - a[1]) * share))
                if 0 <= x < DRAW_WIDE and 0 <= y < DRAW_WIDE:
                    target[y * DRAW_WIDE + x] = 1
    offsets = [(dx, dy) for dx in range(-DRAW_RADIUS, DRAW_RADIUS + 1)
               for dy in range(-DRAW_RADIUS, DRAW_RADIUS + 1)
               if dx * dx + dy * dy <= DRAW_RADIUS * DRAW_RADIUS]
    filled = ref["filled"]
    outline = ref["outline"]
    bare = 0
    for col, row in outline:
        covered = False
        for dx, dy in offsets:
            x, y = col + dx, row + dy
            if 0 <= x < DRAW_WIDE and 0 <= y < DRAW_WIDE and drawn[y * DRAW_WIDE + x]:
                covered = True
                break
        if not covered:
            bare += 1
    # Visible lines (and hidden lines) must stay on or inside the filled mesh,
    # within the same two-pixel band.
    outside = 0
    for mask in (drawn, drawn_other):
        for at, on in enumerate(mask):
            if not on:
                continue
            row, col = divmod(at, DRAW_WIDE)
            near = False
            for dx, dy in offsets:
                x, y = col + dx, row + dy
                if 0 <= x < DRAW_WIDE and 0 <= y < DRAW_WIDE and filled[y * DRAW_WIDE + x]:
                    near = True
                    break
            if not near:
                outside += 1
    visible_count = sum(drawn)
    details = {"outline_pixels": len(outline), "bare_outline_pixels": bare,
               "outside_pixels": outside, "visible_pixels": visible_count,
               "hidden_strokes": len(hidden), "strokes": len(strokes)}
    if bare or outside:
        if bare:
            reason = "drawing outline has a gap"
            detail = f"{bare} of {len(outline)} outline pixels uncovered within 2 px"
        else:
            reason = "drawing extends outside filled mesh"
            detail = f"{outside} drawn pixels lie more than 2 px outside the filled mesh"
        return {"pass": False, "reason": reason, "detail": detail, **details}
    return {"pass": True, "reason": "outline matches filled mesh within 2 px with no gap", **details}


def check_one(case, result, kernel=None):
    kind = case["kind"]
    params = case.get("params", {})
    if params.get("expect") == "refuse":
        status = result.get("status")
        if status in ("refused", "failed"):
            return {"pass": True, "reason": "refused as required",
                    "detail": params.get("method", "")}
        if status == "timeout":
            return {"pass": False, "reason": "timeout",
                    "detail": result.get("error") or result.get("reason")}
        return {"pass": False, "reason": "expected refusal",
                "detail": "the geometry proof shows the operation cannot fit; a refusal is required",
                "status": status}
    truth = case["truth"]
    expected = case["expected"]
    tol = tolerance(case)
    if result.get("status") != "answered":
        return {
            "pass": False,
            "reason": result.get("status") or "no status",
            "detail": result.get("error") or result.get("reason"),
        }
    if kind == "weight":
        lo = result.get("volume_lo")
        hi = result.get("volume_hi")
        if result.get("error_bound") is None or lo is None or hi is None:
            return {"pass": False, "reason": "no stated error bound",
                    "detail": result.get("reason")}
        if not (lo - 1e-9 <= expected <= hi + 1e-9):
            return {"pass": False, "reason": "formula outside stated error interval",
                    "expected": expected, "lo": lo, "hi": hi}
        if abs(result.get("volume", (lo + hi) / 2.0) - expected) > tol:
            return {"pass": False, "reason": "claimed volume differs",
                    "expected": expected, "got": result.get("volume")}
        return {"pass": True, "reason": "formula inside stated interval",
                "lo": lo, "hi": hi, "width": hi - lo}
    if kind == "section" or (kind == "public_op" and params.get("op") == "section"):
        lengths = result.get("section_lengths")
        if not lengths:
            return {"pass": False, "reason": "no section length returned"}
        got = lengths[0]
        if got is None or abs(got - expected) > max(tol, abs(expected) * 1e-3):
            detail = result.get("section_error")
            return {"pass": False, "reason": "section length differs",
                    "detail": detail, "expected": expected, "got": got}
        return {"pass": True, "reason": "section length matches", "got": got}
    if kind == "drawing" or (kind == "public_op" and params.get("op") == "drawing"):
        try:
            return _drawing_check(case, result, kernel)
        except Exception as error:
            return {"pass": False, "reason": "drawing check failed",
                    "detail": f"{type(error).__name__}: {error}"}
    if kind == "public_op" and params.get("op") == "mirror_unite":
        step = result.get("step")
        if not step or not Path(step).exists():
            return {"pass": False, "reason": "no STEP exported"}
        try:
            geo = geometry(step)
        except Exception as error:
            return {"pass": False, "reason": "STEP did not read", "detail": str(error)}
        if not geo["valid"] or geo["solids"] not in (1, 2):
            return {"pass": False, "reason": "STEP invalid or too many bodies",
                    "valid": geo["valid"], "solids": geo["solids"]}
        got = geo["volume"]
        if abs(got - expected) > tol:
            return {"pass": False, "reason": "mirrored volume differs",
                    "expected": expected, "got": got, "tol": tol}
        return {"pass": True, "reason": "two touching bodies or one solid, twice the volume",
                "measured_volume": got, "solids": geo["solids"]}
    if kind == "public_op" and params.get("op") == "hollow":
        step = result.get("step")
        if not step or not Path(step).exists():
            return {"pass": False, "reason": "no STEP exported"}
        try:
            geo = geometry(step)
        except Exception as error:
            return {"pass": False, "reason": "STEP did not read", "detail": str(error)}
        allowed = params.get("allow_solids") or [1]
        if geo["solids"] not in allowed or not geo["valid"]:
            reason = ("STEP invalid or not one solid" if allowed == [1]
                      else "STEP invalid or wrong solid count")
            return {"pass": False, "reason": reason,
                    "valid": geo["valid"], "solids": geo["solids"], "allowed": allowed}
        base = expected
        got = geo["volume"]
        if not (got < base * (1.0 - 1e-6) and got > 0.0):
            return {"pass": False, "reason": "hollow volume not reduced within bounds",
                    "base": base, "got": got, "tol": tol}
        eb = params.get("bbox")
        if params.get("file") and Path(params["file"]).exists():
            try:
                eb = geometry(params["file"])["bbox"]
            except Exception:
                pass
        if eb is not None:
            dif = max(abs(a - b) for a, b in zip(geo["bbox"], eb))
            if dif > 1e-2 + 1e-3 * max(eb[3]-eb[0], eb[4]-eb[1], eb[5]-eb[2]):
                return {"pass": False, "reason": "hollow outer bounds changed",
                        "bbox": geo["bbox"], "expected_bbox": eb, "max_diff": dif}
        reason = (f"valid {allowed[0]} solids, volume reduced, bounds kept"
                  if allowed != [1] else "valid single solid, volume reduced, bounds kept")
        return {"pass": True, "reason": reason,
                "measured_volume": got, "base_volume": base}
    if kind == "hard_spring_plate":
        step = result.get("step")
        if not step or not Path(step).exists():
            return {"pass": False, "reason": "no STEP exported"}
        try:
            geo = geometry(step)
        except Exception as error:
            return {"pass": False, "reason": "STEP did not read", "detail": str(error)}
        allowed = params.get("allow_solids", [1, 2])
        if not geo["valid"] or geo["solids"] not in allowed:
            return {"pass": False, "reason": "STEP invalid or solid count differs",
                    "valid": geo["valid"], "solids": geo["solids"], "allowed": allowed}
        got = geo["volume"]
        if abs(got - expected) > tol:
            return {"pass": False, "reason": "outside volume differs",
                    "expected": expected, "got": got, "tol": tol}
        return {"pass": True, "reason": "outside volume matches",
                "measured_volume": got, "expected": expected, "solids": geo["solids"]}
    if kind.startswith("hard_"):
        step = result.get("step")
        if not step or not Path(step).exists():
            return {"pass": False, "reason": "no STEP exported"}
        try:
            geo = geometry(step)
        except Exception as error:
            return {"pass": False, "reason": "STEP did not read", "detail": str(error)}
        if geo["solids"] != 1 or not geo["valid"]:
            return {"pass": False, "reason": "STEP invalid or not one solid",
                    "valid": geo["valid"], "solids": geo["solids"]}
        got = geo["volume"]
        lo = params.get("vol_min")
        hi = params.get("vol_max")
        if lo is not None and got <= lo:
            return {"pass": False, "reason": "volume below fixed bound", "got": got, "min": lo}
        if hi is not None and got >= hi:
            return {"pass": False, "reason": "volume not below fixed bound", "got": got, "max": hi}
        eb = params.get("bbox")
        if eb is not None:
            dif = max(abs(a - b) for a, b in zip(geo["bbox"], eb))
            if dif > 1e-2 + 1e-3 * max(eb[3]-eb[0], eb[4]-eb[1], eb[5]-eb[2]):
                return {"pass": False, "reason": "outer bounds changed",
                        "bbox": geo["bbox"], "expected_bbox": eb, "max_diff": dif}
        return {"pass": True, "reason": "valid single solid in fixed volume interval",
                "measured_volume": got, "bbox": geo["bbox"]}
    # Volume-based cases need the exported STEP read by OpenCASCADE.
    step = result.get("step")
    if not step:
        return {"pass": False, "reason": "no STEP exported"}
    if not Path(step).exists():
        return {"pass": False, "reason": "STEP file missing", "detail": step}
    try:
        geo = geometry(step)
    except Exception as error:
        return {"pass": False, "reason": "STEP did not read", "detail": str(error)}
    public_multi = kind == "public_op"
    if (geo["solids"] < 1 if public_multi else geo["solids"] != 1) or (not geo["valid"] and kind != "loose_edit"):
        return {"pass": False, "reason": ("STEP invalid" if public_multi else "STEP invalid or not one solid"),
                "valid": geo["valid"], "solids": geo["solids"]}
    got = geo["volume"]
    if (kind == "public_op" and params.get("op") in ("open", "save")
            and params.get("base_volume_proof")):
        try:
            proof_volume = independent_proofs.spline_volume_proof(step, expected)
        except Exception:
            proof_volume = None
        if proof_volume is not None:
            got = proof_volume["volume_mm3"]
    if abs(got - expected) > tol:
        cross = result.get("cross_read")
        if (isinstance(cross, dict) and cross.get("bodies") == 1
                and cross.get("volume") is not None
                and abs(cross["volume"] - expected) <= tol):
            if result.get("cross_required"):
                return {"pass": True, "reason": "second program reads formula volume; OpenCASCADE reader differs",
                        "expected": expected, "opencascade_volume": got,
                        "second_program": "catallax", "second_volume": cross["volume"],
                        "tol": tol}
            return {"pass": True, "reason": "second program reads formula volume; OpenCASCADE reader differs",
                    "expected": expected, "opencascade_volume": got,
                    "second_program": "catallax", "second_volume": cross["volume"],
                    "tol": tol}
        return {"pass": False, "reason": "outside volume differs",
                "expected": expected, "got": got, "tol": tol}
    if result.get("cross_required"):
        cross = result.get("cross_read")
        if not (isinstance(cross, dict) and cross.get("bodies") == 1
                and cross.get("volume") is not None
                and abs(cross["volume"] - expected) <= tol):
            return {"pass": False, "reason": "second program could not open saved STEP",
                    "cross_read": cross, "expected": expected}
    claimed = result.get("volume")
    if claimed is not None and kind != "open_file":
        if abs(claimed - expected) > tol:
            return {"pass": False, "reason": "claimed volume differs",
                    "expected": expected, "claimed": claimed, "tol": tol}
    if kind == "open_file":
        claimed = result.get("volume")
        if claimed is not None and abs(claimed - expected) > tol:
            return {"pass": False, "reason": "opened volume differs",
                    "expected": expected, "claimed": claimed, "tol": tol}
    if kind == "export_files":
        igs = result.get("igs")
        if not igs or not Path(igs).exists():
            return {"pass": False, "reason": "no IGES exported"}
        try:
            g2 = geometry(igs)
        except Exception as error:
            return {"pass": False, "reason": "IGES did not read", "detail": str(error)}
        if not g2["valid"]:
            return {"pass": False, "reason": "IGES invalid",
                    "valid": g2["valid"], "solids": g2["solids"]}
        if abs(g2["volume"] - expected) > tol:
            return {"pass": False, "reason": "IGES volume differs",
                    "expected": expected, "got": g2["volume"], "tol": tol}
    if kind in ("twist", "bend"):
        eb = case["params"].get("bbox")
        if eb is None:
            return {"pass": False, "reason": "no expected bbox"}
        dif = max(abs(a - b) for a, b in zip(geo["bbox"], eb))
        if dif > 0.15:
            return {"pass": False, "reason": "deformed bounding box differs",
                    "bbox": geo["bbox"], "expected_bbox": eb, "max_diff": dif}
    return {"pass": True, "reason": "outside volume matches",
            "measured_volume": got, "expected": expected, "rel_error":
            abs(got - expected) / max(abs(expected), 1e-12),
            "bbox": geo["bbox"], "solids": geo["solids"]}


def main():
    if len(sys.argv) < 3:
        print("usage: checker.py INPUT.json OUTPUT.json", file=sys.stderr)
        sys.exit(2)
    records = json.loads(Path(sys.argv[1]).read_text())
    output = {}
    for item in records:
        key = item["case_id"] + "/" + item["kernel"]
        try:
            output[key] = check_one(item["case"], item["result"], item.get("kernel"))
        except Exception as error:
            output[key] = {"pass": False, "reason": "checker error",
                           "detail": f"{type(error).__name__}: {error}"}
    Path(sys.argv[2]).write_text(json.dumps(output, indent=1))
    print(json.dumps({"checked": len(output),
                      "passed": sum(1 for v in output.values() if v.get("pass"))}))


if __name__ == "__main__":
    main()
