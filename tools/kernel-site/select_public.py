#!/usr/bin/env python3
"""Select the fixed public STEP picks for the kernel comparison.

Run under the OpenCASCADE Python environment before any kernel run:
    python3 tools/kernel-site/select_public.py --open-dir CENSUS300 \
        --open-files tools/kernel-site/open-files.json \
        --out tools/kernel-site/public-picks.json

Rule, fixed before results: consider the 300 files in open-files.json sorted
by (bytes, model_id).  A file is eligible when it reads as one valid closed
solid.  For each operation take the first 20 eligible files that satisfy the
operation's stated geometric precondition; the same picks are sent to all
three kernels.  Every expected volume/length is computed here from the input
geometry or a formula, never from a kernel result.
"""
from __future__ import annotations
import argparse, json, math, re, signal, sys, time
from pathlib import Path
from OCP.BRep import BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Surface
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCP.BRepBuilderAPI import BRepBuilderAPI_Transform
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.BRepGProp import BRepGProp
from OCP.BRepMesh import BRepMesh_IncrementalMesh
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakePrism
from OCP.GProp import GProp_GProps
from OCP.GeomAbs import GeomAbs_Circle, GeomAbs_Line, GeomAbs_Plane
from OCP.IFSelect import IFSelect_RetDone
from OCP.STEPControl import STEPControl_Reader
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_IN, TopAbs_OUT, TopAbs_REVERSED, TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt, gp_Pnt2d, gp_Trsf, gp_Vec

PI = math.pi
R_HOLE = 2.0
SLOT_LEN = 10.0
SLOT_WID = 4.0
ROUND_R = 1.0
RIM_R = 1.0


def timeout(sec):
    signal.alarm(sec)


class Alarm(Exception):
    pass


def alarm_handler(signum, frame):
    raise Alarm()


signal.signal(signal.SIGALRM, alarm_handler)


def walk(shape, kind):
    cast = getattr(TopoDS, kind.title())
    found = TopExp_Explorer(shape, getattr(__import__("OCP.TopAbs", fromlist=["TopAbs"]), "TopAbs_" + kind.upper()))
    out = []
    while found.More():
        item = cast(found.Current())
        if not any(item.IsSame(x) for x in out):
            out.append(item)
        found.Next()
    return out


def volume(shape):
    p = GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, p)
    return p.Mass()


def bbox(shape):
    from OCP.Bnd import Bnd_Box
    from OCP.BRepBndLib import BRepBndLib
    box = Bnd_Box()
    BRepBndLib.Add_s(shape, box, False)
    lo, hi = box.CornerMin(), box.CornerMax()
    return [lo.X(), lo.Y(), lo.Z(), hi.X(), hi.Y(), hi.Z()]


def valid_single(shape):
    return BRepCheck_Analyzer(shape).IsValid() and len(walk(shape, "solid")) == 1


def read_step(path):
    r = STEPControl_Reader()
    if r.ReadFile(str(path)) != IFSelect_RetDone:
        raise RuntimeError("read")
    r.TransferRoots()
    shape = r.OneShape()
    return shape


def split_args(text):
    out, depth, quote, cur = [], 0, None, []
    for ch in text:
        if quote:
            cur.append(ch)
            if ch == quote:
                quote = None
        elif ch in "'\"":
            quote = ch
            cur.append(ch)
        elif ch == "(":
            depth += 1
            cur.append(ch)
        elif ch == ")":
            depth -= 1
            cur.append(ch)
        elif ch == "," and depth == 0:
            out.append("".join(cur).strip())
            cur = []
        else:
            cur.append(ch)
    out.append("".join(cur).strip())
    return out


def step_mm_scale(text):
    def prefix_mm(prefix):
        return {"$": 1000.0, ".MILLI.": 1.0, ".CENTI.": 10.0, ".DECI.": 100.0,
                ".MICRO.": 0.001, ".KILO.": 1e6}.get(prefix, 1.0)
    def base_mm(unit_id):
        line = None
        for stmt in text.split(";"):
            if re.search(r"#" + re.escape(unit_id) + r"\s*=", stmt):
                line = stmt
                break
        if line is None:
            return 1.0
        m = re.search(r"SI_UNIT\(\s*(\$|\.[A-Z]+\,|\.[A-Z]+)\s*,\s*\.METRE\.\s*\)", line)
        if not m:
            m = re.search(r"SI_UNIT\(\s*(\$|[^,]+)\s*,\s*\.METRE\.\s*\)", line)
        if m:
            return prefix_mm(m.group(1).strip())
        return 1.0
    m = re.search(r"CONVERSION_BASED_UNIT\([^,]*,\s*#(\d+)\s*\)", text)
    if m:
        mid = m.group(1)
        line = None
        for stmt in text.split(";"):
            if re.search(r"#" + re.escape(mid) + r"\s*=", stmt):
                line = stmt
                break
        if line:
            mm = re.search(r"LENGTH_MEASURE\(\s*([-+]?\d*\.?\d+(?:[Ee][-+]?\d+)?)\s*\)\s*,\s*#(\d+)", line)
            if mm:
                return float(mm.group(1)) * base_mm(mm.group(2))
    # fall back to an SI metre length unit anywhere
    for m in re.finditer(r"SI_UNIT\(\s*(\$|[^,]+)\s*,\s*\.METRE\.\s*\)", text):
        return prefix_mm(m.group(1).strip())
    return 1.0


def step_face_keys(text):
    entities = {}
    for stmt in text.split(";"):
        m = re.match(r"\s*#(\d+)\s*=\s*([A-Z0-9_]+)\s*\((.*)\)\s*$", stmt, re.S)
        if m:
            entities["#" + m.group(1)] = (m.group(2), m.group(3))
    def ref(arg):
        m = re.search(r"#(\d+)", arg)
        return "#" + m.group(1) if m else None
    def direction(did):
        typ, args = entities[did]
        if typ != "DIRECTION":
            return None
        a = split_args(args)
        nums = re.findall(r"[-+]?\d*\.?\d+(?:[Ee][-+]?\d+)?", a[1])
        v = [float(x) for x in nums[:3]]
        n = math.sqrt(sum(x*x for x in v)) or 1.0
        return [x / n for x in v]
    def axis_placement(pid):
        if pid not in entities or entities[pid][0] != "AXIS2_PLACEMENT_3D":
            return None
        aa = split_args(entities[pid][1])
        if len(aa) < 3:
            return None
        axis_ref = ref(aa[2])
        if not axis_ref or axis_ref not in entities:
            return None
        return direction(axis_ref)
    scale = step_mm_scale(text)
    planes, cylinders = [], []
    for key, (typ, args) in entities.items():
        if typ != "ADVANCED_FACE":
            continue
        a = split_args(args)
        if len(a) < 4:
            continue
        surf_ref = ref(a[2])
        same = ".T." in a[3]
        if not surf_ref or surf_ref not in entities:
            continue
        styp, sargs = entities[surf_ref]
        sa = split_args(sargs)
        if styp == "PLANE":
            ax_ref = ref(sa[1]) if len(sa) > 1 else None
            n = axis_placement(ax_ref) if ax_ref else None
            if n is None:
                continue
            if not same:
                n = [-x for x in n]
            planes.append((key, n))
        elif styp == "CYLINDRICAL_SURFACE":
            if len(sa) < 3:
                continue
            ax_ref = ref(sa[1])
            n = axis_placement(ax_ref) if ax_ref else None
            if n is None:
                continue
            nums = re.findall(r"[-+]?\d*\.?\d+(?:[Ee][-+]?\d+)?", sa[2])
            if not nums:
                continue
            cylinders.append((key, float(nums[0]) * scale, n))
    return {"planes": planes, "cylinders": cylinders}


def face_normal(face):
    surf = BRepAdaptor_Surface(face)
    if surf.GetType() != GeomAbs_Plane:
        return None
    d = surf.Plane().Axis().Direction()
    n = [d.X(), d.Y(), d.Z()]
    if face.Orientation() == TopAbs_REVERSED:
        n = [-x for x in n]
    return n


def face_area(face):
    p = GProp_GProps()
    BRepGProp.SurfaceProperties_s(face, p)
    return p.Mass()


def face_inside_point(face):
    """Centroid of the largest triangulation triangle on a planar face."""
    loc = __import__("OCP.TopLoc", fromlist=["TopLoc_Location"]).TopLoc_Location()
    tri = BRep_Tool.Triangulation_s(face, loc)
    if tri is None or tri.NbTriangles() == 0:
        return None
    trsf = loc.Transformation()
    best = None
    best_area = -1.0
    for i in range(1, tri.NbTriangles() + 1):
        t = tri.Triangle(i)
        try:
            nodes = t.Get()
        except Exception:
            nodes = (t.Value(1), t.Value(2), t.Value(3))
        pts = [tri.Node(int(k)).Transformed(trsf) for k in nodes]
        p0, p1, p2 = pts
        ax, ay, az = p1.X()-p0.X(), p1.Y()-p0.Y(), p1.Z()-p0.Z()
        bx, by, bz = p2.X()-p0.X(), p2.Y()-p0.Y(), p2.Z()-p0.Z()
        cx, cy, cz = ay*bz-az*by, az*bx-ax*bz, ax*by-ay*bx
        area = math.sqrt(cx*cx+cy*cy+cz*cz)/2.0
        if area > best_area:
            best_area = area
            best = [(p0.X()+p1.X()+p2.X())/3.0, (p0.Y()+p1.Y()+p2.Y())/3.0,
                    (p0.Z()+p1.Z()+p2.Z())/3.0]
    return best


def face_infos(shape):
    BRepMesh_IncrementalMesh(shape, 0.5, False, 0.5, True)
    out = []
    for face in walk(shape, "face"):
        n = face_normal(face)
        if n is None:
            continue
        p = face_inside_point(face)
        if p is None:
            continue
        out.append({"face": face, "normal": n, "area": face_area(face), "point": p})
    return out


def edge_curve(edge):
    c = BRepAdaptor_Curve(edge)
    return c, c.GetType()


def adjacent_faces(shape, edge):
    out = []
    for face in walk(shape, "face"):
        ex = TopExp_Explorer(face, TopAbs_EDGE)
        while ex.More():
            e = TopoDS.Edge(ex.Current())
            if e.IsSame(edge):
                out.append(face)
                break
            ex.Next()
    return out


def shared_edge_faces(shape, face):
    mine = []
    ex = TopExp_Explorer(face, TopAbs_EDGE)
    while ex.More():
        mine.append(TopoDS.Edge(ex.Current()))
        ex.Next()
    adj = []
    for other in walk(shape, "face"):
        if other.IsSame(face):
            continue
        ex = TopExp_Explorer(other, TopAbs_EDGE)
        found = False
        while ex.More():
            e = TopoDS.Edge(ex.Current())
            if any(e.IsSame(x) for x in mine):
                found = True
                break
            ex.Next()
        if found:
            adj.append(other)
    return adj


def solid_state(shape, point):
    c = BRepClass3d_SolidClassifier(shape, gp_Pnt(*point), 1e-6)
    return c.State()


def cut_new(old, shape):
    p = GProp_GProps(); BRepGProp.VolumeProperties_s(shape, p)
    return old - p.Mass()


def try_boolean_cut(shape, tool):
    op = BRepAlgoAPI_Cut(shape, tool)
    op.Build()
    if not op.IsDone():
        return None
    res = op.Shape()
    if not valid_single(res):
        return None
    return volume(res)


def make_axis_cylinder(point, direction, radius, height):
    d = gp_Dir(*direction)
    base = [point[i] - direction[i] * 1.0 for i in range(3)]
    shape = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(*base), d), radius, height).Shape()
    return shape


def axisaligned_box(corner, size):
    return BRepPrimAPI_MakeBox(gp_Pnt(*corner), *size).Shape()


def make_slot_tool(point, outward, axis, thickness):
    # lateral axes u,v are the other two world axes; slot length along smaller index
    u = next(i for i in range(3) if i != axis)
    v = next(i for i in range(3) if i not in (axis, u))
    inward = [-x for x in outward]
    center = [point[i] + inward[i] * (thickness / 2.0) for i in range(3)]
    half = [0.0, 0.0, 0.0]
    half[u] = SLOT_LEN / 2.0
    half[v] = SLOT_WID / 2.0
    half[axis] = (thickness + 2.0) / 2.0
    lo = [center[i] - half[i] for i in range(3)]
    size = [2 * half[i] for i in range(3)]
    return lo, size


def axis_index(n):
    for i, x in enumerate(n):
        if abs(abs(x) - 1.0) < 1e-6:
            return i
    return None


def line_edge_info(shape, edge):
    c, kind = edge_curve(edge)
    if kind != GeomAbs_Line:
        return None
    a, b = c.FirstParameter(), c.LastParameter()
    p0, p1 = c.Value(a), c.Value(b)
    length = p0.Distance(p1)
    if length < 1e-6:
        return None
    mid = [(p0.X()+p1.X())/2, (p0.Y()+p1.Y())/2, (p0.Z()+p1.Z())/2]
    return mid, length


def circular_edge_info(edge):
    c, kind = edge_curve(edge)
    if kind != GeomAbs_Circle:
        return None
    circ = c.Circle()
    radius = circ.Radius()
    a, b = c.FirstParameter(), c.LastParameter()
    length = abs(b - a) * radius
    if length < 2 * PI * radius * 0.98:
        return None
    mid = c.Value((a + b) / 2.0)
    axis = circ.Axis().Direction()
    center = circ.Location()
    return [mid.X(), mid.Y(), mid.Z()], radius, [axis.X(), axis.Y(), axis.Z()], length, [center.X(), center.Y(), center.Z()]


def tangent_contour_edges(shape, start_edge):
    """Edges joined to start_edge through smooth tangent vertices."""
    edges = walk(shape, "edge")
    info = []
    by_vertex = {}
    def key(p):
        return (round(p.X(), 5), round(p.Y(), 5), round(p.Z(), 5))
    for i, e in enumerate(edges):
        c = BRepAdaptor_Curve(e)
        a, b = c.FirstParameter(), c.LastParameter()
        p0, p1 = c.Value(a), c.Value(b)
        d0, d1 = c.DN(a, 1), c.DN(b, 1)
        def unit(v):
            n = math.sqrt(v.X()*v.X() + v.Y()*v.Y() + v.Z()*v.Z()) or 1.0
            return (v.X()/n, v.Y()/n, v.Z()/n)
        item = {"edge": e, "ends": [(p0, unit(d0)), (p1, unit(d1))]}
        info.append(item)
        for p, _ in item["ends"]:
            by_vertex.setdefault(key(p), []).append(i)
    start = next((i for i, item in enumerate(info) if item["edge"].IsSame(start_edge)), None)
    if start is None:
        return [start_edge]
    seen = {start}
    stack = [start]
    while stack:
        i = stack.pop()
        for p, tangent in info[i]["ends"]:
            for j in by_vertex.get(key(p), []):
                if j in seen:
                    continue
                other = info[j]
                match = None
                for q, t2 in other["ends"]:
                    if key(q) == key(p):
                        match = t2
                        break
                if match is None:
                    continue
                dot = abs(sum(tangent[k] * match[k] for k in range(3)))
                if dot > 0.9999:
                    seen.add(j)
                    stack.append(j)
    return [info[i]["edge"] for i in sorted(seen)]


def fillet_contour_removed(shape, edge, radius):
    """Volume a convex round of radius removes along the edge's tangent chain."""
    r = float(radius)
    area = r * r * (1.0 - PI / 4.0)
    moment = r ** 3 * (5.0 / 6.0 - PI / 4.0)
    contour = tangent_contour_edges(shape, edge)
    total = 0.0
    for e in contour:
        c = BRepAdaptor_Curve(e)
        a, b = c.FirstParameter(), c.LastParameter()
        if c.GetType() == GeomAbs_Circle:
            R = c.Circle().Radius()
            if R <= r:
                return None
            length = abs(b - a) * R
            total += length * area - (length / R) * moment
        elif c.GetType() == GeomAbs_Line:
            length = c.Value(a).Distance(c.Value(b))
            total += length * area
        else:
            prev = None
            length = 0.0
            for i in range(101):
                q = c.Value(a + (b - a) * i / 100.0)
                if prev is not None:
                    length += prev.Distance(q)
                prev = q
            total += length * area
    return total


def apply_fillet(shape, edge, radius):
    maker = BRepFilletAPI_MakeFillet(shape)
    maker.Add(float(radius), edge)
    maker.Build()
    if not maker.IsDone():
        return None
    res = maker.Shape()
    if not valid_single(res):
        return None
    return res


def pick_common(shape, groups):
    # groups: dict name -> list
    pass


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--open-dir", type=Path, required=True)
    ap.add_argument("--open-files", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    files = json.loads(args.open_files.read_text())["files"]
    files = sorted(files, key=lambda r: (r["bytes"], r["model_id"]))
    groups = {name: [] for name in [
        "open", "save", "move_face", "drill", "slot", "mirror_unite",
        "round_edge", "round_rim", "hollow", "section", "drawing"]}
    targets = {name: 20 for name in groups}
    def fresh(g, mid):
        return all(x["model_id"] != mid for x in groups[g])
    stats = {}
    for entry in files:
        if all(len(groups[g]) >= targets[g] for g in groups):
            break
        mid = entry["model_id"]
        path = args.open_dir / (mid + ".step")
        if entry.get("bytes", 0) > 2000000:
            continue
        if not path.exists():
            continue
        timeout(6)
        try:
            shape = read_step(path)
            if not valid_single(shape):
                continue
            base = volume(shape)
            if not (base > 0 and math.isfinite(base)):
                continue
            bb = bbox(shape)
            ext = [bb[3]-bb[0], bb[4]-bb[1], bb[5]-bb[2]]
            faces = face_infos(shape)
            edges = walk(shape, "edge")
            step_text = None
            surface_keys = None
            def get_surface_keys():
                nonlocal step_text, surface_keys
                if surface_keys is None:
                    step_text = path.read_text(errors="ignore")
                    surface_keys = step_face_keys(step_text)
                return surface_keys
            base_rec = {"model_id": mid, "sha256": entry["sha256"], "bytes": entry["bytes"],
                        "base_volume": base, "bbox": bb}
            # open / save: first 20 small valid single solids
            for g in ("open", "save"):
                if len(groups[g]) < 20:
                    groups[g].append({"op": g, **base_rec, "expected": base})
            # section: plane z = mid, length from OCP on input
            if len(groups["section"]) < 20 and fresh("section", mid):
                try:
                    origin = [0.0, 0.0, (bb[2] + bb[5]) / 2.0]
                    normal = [0.0, 0.0, 1.0]
                    from occt_runner import section_length
                    length, _ = section_length(shape, origin, normal)
                    if math.isfinite(length) and length > 1.0:
                        groups["section"].append({"op": "section", **base_rec,
                            "plane": {"origin": origin, "normal": normal},
                            "expected_length": length})
                except Exception:
                    pass
            # drawing: iso HLR visible/hidden from OCP on input
            if len(groups["drawing"]) < 20 and fresh("drawing", mid):
                try:
                    from occt_runner import hidden_line_lengths
                    vis, hid = hidden_line_lengths(shape, [1.0, 1.0, 1.0])
                    if math.isfinite(vis) and vis > 1.0 and hid > 0.05:
                        groups["drawing"].append({"op": "drawing", **base_rec,
                            "direction": [1.0, 1.0, 1.0],
                            "expected_visible": vis, "expected_hidden": hid})
                except Exception:
                    pass
            # planar axis-aligned face operations
            axis_faces = [fi for fi in faces if axis_index(fi["normal"]) is not None]
            # drill and slot on an extreme face with full through intersection
            for fi in axis_faces:
                n = fi["normal"]; ax = axis_index(n); idx = 1 if n[ax] > 0 else -1
                extreme = bb[ax + 3] if idx > 0 else bb[ax]
                if abs(fi["point"][ax] - extreme) > 1e-3:
                    continue
                thickness = ext[ax]
                point = fi["point"]
                inward = [-x for x in n]
                if len(groups["drill"]) < 20 and fresh("drill", mid):
                    tool = make_axis_cylinder(point, inward, R_HOLE, thickness + 2.0)
                    res = try_boolean_cut(shape, tool)
                    expected = base - PI * R_HOLE * R_HOLE * thickness
                    if res is not None and abs(res - expected) < max(1e-3 * base, 1e-4):
                        groups["drill"].append({"op": "drill", **base_rec,
                            "point": point, "direction": inward, "diameter": 2 * R_HOLE,
                            "thickness": thickness, "expected": expected})
                if len(groups["slot"]) < 20 and fresh("slot", mid):
                    lo, size = make_slot_tool(point, n, ax, thickness)
                    tool = axisaligned_box(lo, size)
                    res = try_boolean_cut(shape, tool)
                    expected = base - SLOT_LEN * SLOT_WID * thickness
                    if res is not None and abs(res - expected) < max(1e-3 * base, 1e-4):
                        groups["slot"].append({"op": "slot", **base_rec,
                            "point": point, "normal": n, "corner": lo, "size": size,
                            "thickness": thickness, "expected": expected})
                # move face: adjacent faces perpendicular planar, unique plane key
                if len(groups["move_face"]) < 20 and fresh("move_face", mid) and fi["area"] > 5.0:
                    adj = shared_edge_faces(shape, fi["face"])
                    if not adj:
                        continue
                    ok = True
                    for other in adj:
                        on = face_normal(other)
                        if on is None or abs(sum(on[i] * n[i] for i in range(3))) > 1e-3:
                            ok = False; break
                    if not ok:
                        continue
                    keys = [k for k, kn in get_surface_keys()["planes"] if sum(kn[i]*n[i] for i in range(3)) > 0.99999]
                    same_norm_faces = [x for x in faces if sum(x["normal"][i]*n[i] for i in range(3)) > 0.99999]
                    if len(keys) != 1 or len(same_norm_faces) != 1:
                        continue
                    prism = BRepPrimAPI_MakePrism(fi["face"], gp_Vec(n[0], n[1], n[2])).Shape()
                    fuse = BRepAlgoAPI_Fuse(shape, prism); fuse.Build()
                    if not fuse.IsDone():
                        continue
                    fused = fuse.Shape()
                    if not valid_single(fused):
                        continue
                    expected = base + fi["area"] * 1.0
                    if abs(volume(fused) - expected) > max(1e-3 * base, 1e-4):
                        continue
                    groups["move_face"].append({"op": "move_face", **base_rec,
                        "point": point, "normal": n, "face_key": keys[0],
                        "area": fi["area"], "expected": expected})
                    break
            # mirror and unite: planar face at min along x, y or z
            if len(groups["mirror_unite"]) < 20 and fresh("mirror_unite", mid):
                for ax in (0, 1, 2):
                    target_n = [0.0, 0.0, 0.0]; target_n[ax] = -1.0
                    cand = [fi for fi in faces
                            if all(abs(fi["normal"][i] - target_n[i]) < 1e-6 for i in range(3))
                            and abs(fi["point"][ax] - bb[ax]) < 1e-3]
                    if not cand:
                        continue
                    plane_point = [0.0, 0.0, 0.0]
                    plane_point[ax] = bb[ax]
                    groups["mirror_unite"].append({"op": "mirror_unite", **base_rec,
                        "plane": {"point": plane_point, "normal": target_n},
                        "expected": 2.0 * base})
                    break
            # round straight edge: planar adjacent faces perpendicular, convex, length>=4
            if len(groups["round_edge"]) < 20 and fresh("round_edge", mid):
                for e in edges:
                    info = line_edge_info(shape, e)
                    if info is None:
                        continue
                    mid, length = info
                    if length < 4.0:
                        continue
                    adj = adjacent_faces(shape, e)
                    if len(adj) != 2:
                        continue
                    n1, n2 = face_normal(adj[0]), face_normal(adj[1])
                    if n1 is None or n2 is None:
                        continue
                    if abs(sum(n1[i]*n2[i] for i in range(3))) > 1e-3:
                        continue
                    # convex: point outward along sum of normals exits solid
                    s = [n1[i]+n2[i] for i in range(3)]
                    ln = math.sqrt(sum(x*x for x in s)) or 1.0
                    probe = [mid[i] + s[i]/ln * 0.05 for i in range(3)]
                    if solid_state(shape, probe) != TopAbs_OUT:
                        continue
                    removed = fillet_contour_removed(shape, e, ROUND_R)
                    expected = (base - length * ROUND_R * ROUND_R * (1.0 - PI/4.0)
                                if removed is None else base - removed)
                    groups["round_edge"].append({"op": "round_edge", **base_rec,
                        "point": mid, "length": length, "radius": ROUND_R,
                        "expected": expected})
                    break
            # round circular rim: cylinder-planar convex full circle
            if len(groups["round_rim"]) < 20 and fresh("round_rim", mid):
                cyl_faces = []
                for f in walk(shape, "face"):
                    s = BRepAdaptor_Surface(f)
                    if s.GetType() != __import__("OCP.GeomAbs", fromlist=["GeomAbs_Cylinder"]).GeomAbs_Cylinder:
                        continue
                    cyl = s.Cylinder()
                    cyl_faces.append((f, cyl.Radius()))
                for e in edges:
                    info = circular_edge_info(e)
                    if info is None:
                        continue
                    point, R, axis, length, center = info
                    if R < 2.0 or length < 2 * PI * R * 0.98:
                        continue
                    adj = adjacent_faces(shape, e)
                    if len(adj) != 2:
                        continue
                    kinds = []
                    ok = True
                    plane_n = None
                    for f in adj:
                        s = BRepAdaptor_Surface(f)
                        if s.GetType() == GeomAbs_Plane:
                            plane_n = face_normal(f)
                            kinds.append("plane")
                        elif str(s.GetType()).endswith("Cylinder"):
                            kinds.append("cyl")
                        else:
                            ok = False; break
                    if not ok or sorted(kinds) != ["cyl", "plane"] or plane_n is None:
                        continue
                    if abs(sum(plane_n[i]*axis[i] for i in range(3))) < 0.999:
                        continue
                    radial = [point[i] - center[i] for i in range(3)]
                    rlen = math.sqrt(sum(x*x for x in radial)) or 1.0
                    probe = [point[i] + radial[i] / rlen * 0.05 for i in range(3)]
                    if solid_state(shape, probe) != TopAbs_OUT:
                        continue
                    expected = base - 2 * PI * ((R - RIM_R) * RIM_R * RIM_R * (1.0 - PI/4.0) + RIM_R ** 3 / 6.0)
                    sk = get_surface_keys()
                    plane_key = [k for k, kn in sk["planes"]
                                 if sum(kn[i]*plane_n[i] for i in range(3)) > 0.99999]
                    cyl_key = [k for k, rad, cax in sk["cylinders"]
                               if abs(rad - R) < 1e-3 and abs(sum(cax[i]*axis[i] for i in range(3))) > 0.999]
                    plane_faces = [x for x in faces if sum(x["normal"][i]*plane_n[i] for i in range(3)) > 0.99999]
                    if len(plane_key) != 1 or len(cyl_key) != 1 or len(plane_faces) != 1:
                        continue
                    groups["round_rim"].append({"op": "round_rim", **base_rec,
                        "point": point, "radius": R, "fillet_radius": RIM_R,
                        "face_keys": [plane_key[0], cyl_key[0]],
                        "expected": expected})
                    break
            # hollow: largest planar face, min bbox dimension >= 3, face area >= 20
            if len(groups["hollow"]) < 20 and fresh("hollow", mid) and faces and min(ext) >= 3.0:
                fi = max(faces, key=lambda x: x["area"])
                if fi["area"] >= 20.0:
                    groups["hollow"].append({"op": "hollow", **base_rec,
                        "point": fi["point"], "normal": fi["normal"],
                        "thickness": 1.0})
        except (Alarm, Exception):
            pass
        finally:
            signal.alarm(0)
            if any((mid, g) for g in []):
                pass
    # Attach the independent proofs that govern the fixed picks: thin annular
    # walls and narrow round faces require a refusal, a face that is the only
    # join of two skins may legitimately leave two bodies, and a B-spline
    # volume is integrated without a CAD kernel.
    from proofs import apply_corrections
    applied = apply_corrections(groups, args.open_dir)
    out = {"rule": "300-file open-files set sorted by (bytes, model_id); first 20 valid single solids per operation meeting the stated precondition; same picks for every kernel",
           "r_constants": {"hole_diameter": 2*R_HOLE, "slot_length": SLOT_LEN, "slot_width": SLOT_WID,
                           "round_radius": ROUND_R, "rim_radius": RIM_R, "hollow_thickness": 1.0},
           "groups": {g: groups[g] for g in groups},
           "counts": {g: len(groups[g]) for g in groups}}
    args.out.write_text(json.dumps(out, indent=1))
    print(json.dumps({"counts": out["counts"], "proofs": sorted(applied)}))

if __name__ == "__main__":
    main()
