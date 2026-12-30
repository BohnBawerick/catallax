"""Parts for an outside check. OpenCASCADE builds them and is the measure of each file."""
import json, math, os, re, sys

from OCP.BRep import BRep_Builder
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCP.BRepBuilderAPI import (
    BRepBuilderAPI_MakeEdge,
    BRepBuilderAPI_MakeFace,
    BRepBuilderAPI_MakeWire,
    BRepBuilderAPI_Transform,
)
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.BRepPrimAPI import (
    BRepPrimAPI_MakeBox,
    BRepPrimAPI_MakeCone,
    BRepPrimAPI_MakeCylinder,
    BRepPrimAPI_MakePrism,
    BRepPrimAPI_MakeRevol,
    BRepPrimAPI_MakeSphere,
    BRepPrimAPI_MakeTorus,
)
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.GProp import GProp_GProps
from OCP.Geom import Geom_BSplineSurface
from OCP.GeomAPI import GeomAPI_PointsToBSpline
from OCP.STEPControl import STEPControl_Reader, STEPControl_Writer
from OCP.STEPControl import STEPControl_StepModelType as SM
from OCP.TopAbs import TopAbs_ShapeEnum as SE
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS, TopoDS_Compound
from OCP.gp import gp_Ax1, gp_Ax2, gp_Circ, gp_Dir, gp_Pnt, gp_Trsf, gp_Vec
from OCP.collections import Array1_gp_Pnt as TColgp_Array1OfPnt, Array2_gp_Pnt as TColgp_Array2OfPnt
from OCP.collections import Array1_double as TColStd_Array1OfReal, Array1_int as TColStd_Array1OfInteger

for name in ("Face", "Edge", "Wire", "Shell"):
    if not hasattr(TopoDS, name + "_s"):
        setattr(TopoDS, name + "_s", staticmethod(getattr(TopoDS, name)))

out = sys.argv[1]
os.makedirs(out, exist_ok=True)


def volume(shape):
    props = GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, props, 1e-8)
    return props.Mass()


def faces(shape):
    count = 0
    explorer = TopExp_Explorer(shape, SE.TopAbs_FACE)
    while explorer.More():
        count += 1
        explorer.Next()
    return count


def valid(shape):
    return bool(BRepCheck_Analyzer(shape).IsValid())


def axis(origin=(0, 0, 0), direction=(0, 0, 1)):
    return gp_Ax2(gp_Pnt(*origin), gp_Dir(*direction))


def move(shape, x, y, z):
    trsf = gp_Trsf()
    trsf.SetTranslation(gp_Vec(x, y, z))
    return BRepBuilderAPI_Transform(shape, trsf, True).Shape()


def write_step(shape, path):
    writer = STEPControl_Writer()
    writer.Transfer(shape, SM.STEPControl_AsIs)
    if writer.Write(path) != 1:
        raise RuntimeError("step write failed")


def read_step(path):
    reader = STEPControl_Reader()
    if reader.ReadFile(path) != 1:
        raise RuntimeError("step read failed")
    reader.TransferRoots()
    return reader.OneShape()


def box(a, b, c, origin=(0, 0, 0)):
    return BRepPrimAPI_MakeBox(gp_Pnt(*origin), a, b, c).Shape()


def cylinder(radius, height, origin=(0, 0, 0), direction=(0, 0, 1)):
    return BRepPrimAPI_MakeCylinder(axis(origin, direction), radius, height).Shape()


def cone(bottom, top, height, origin=(0, 0, 0)):
    return BRepPrimAPI_MakeCone(axis(origin), bottom, top, height).Shape()


def sphere(radius, origin=(0, 0, 0)):
    return BRepPrimAPI_MakeSphere(gp_Pnt(*origin), radius).Shape()


def torus(major, minor, origin=(0, 0, 0)):
    return BRepPrimAPI_MakeTorus(axis(origin), major, minor).Shape()


def cut(a, b):
    return BRepAlgoAPI_Cut(a, b).Shape()


def fuse(a, b):
    return BRepAlgoAPI_Fuse(a, b).Shape()


def compound(shapes):
    built = BRep_Builder()
    whole = TopoDS_Compound()
    built.MakeCompound(whole)
    for shape in shapes:
        built.Add(whole, shape)
    return whole


COORD = re.compile(
    r"((?:CARTESIAN_POINT|DIRECTION)\s*\(\s*'[^']*'\s*,\s*\()([^)]*)(\)\s*\))",
    re.S,
)
NUMBER = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[Ee][-+]?\d+)?")


def shorten(text, digits):
    def one(match):
        def num(token):
            value = float(token.group(0))
            written = f"{value:.{digits}g}"
            return written.replace("e", "E")
        return match.group(1) + NUMBER.sub(num, match.group(2)) + match.group(3)
    return COORD.sub(one, text)



def prism(points, height):
    wire = None
    edges = []
    for i, p in enumerate(points):
        q = points[(i + 1) % len(points)]
        edges.append(BRepBuilderAPI_MakeEdge(gp_Pnt(p[0], p[1], 0), gp_Pnt(q[0], q[1], 0)).Edge())
    builder = BRepBuilderAPI_MakeWire()
    for edge in edges:
        builder.Add(edge)
    face = BRepBuilderAPI_MakeFace(builder.Wire()).Face()
    return BRepPrimAPI_MakePrism(face, gp_Vec(0, 0, height)).Shape()


def fillet(shape, radius):
    maker = BRepFilletAPI_MakeFillet(shape)
    explorer = TopExp_Explorer(shape, SE.TopAbs_EDGE)
    maker.Add(radius, TopoDS.Edge_s(explorer.Current()))
    return maker.Shape()


def turned(shape):
    trsf = gp_Trsf()
    trsf.SetRotation(gp_Ax1(gp_Pnt(3, 7, 1), gp_Dir(1, 2, 3)), 0.7)
    return BRepBuilderAPI_Transform(shape, trsf, True).Shape()


shapes = []  # name, shape, formula
for i, (a, b, c) in enumerate(((1000, 600, 0.05), (300, 300, 0.02), (800, 500, 0.1), (500, 20, 0.01), (2000, 1000, 0.15))):
    shapes.append((f"plate-{i}", box(a, b, c), a * b * c))
for i, depth in enumerate((0.02, 0.04)):
    shapes.append((f"pocket-{i}", cut(box(400, 300, 80), box(100, 80, depth + 1, (50, 60, 80 - depth))), 400 * 300 * 80 - 100 * 80 * depth))
    shapes.append((f"boss-{i}", fuse(box(400, 300, 20), box(40, 30, depth, (90, 70, 20))), 400 * 300 * 20 + 40 * 30 * depth))
    shapes.append((f"step-{i}", cut(box(500, 200, 50), box(300, 220, depth + 1, (260, -10, 50 - depth))), 500 * 200 * 50 - 240 * 200 * depth))
    shapes.append((f"round-pocket-{i}", cut(box(400, 300, 40), cylinder(25, depth + 1, (120, 100, 40 - depth))), 400 * 300 * 40 - math.pi * 625 * depth))
    shapes.append((f"round-boss-{i}", fuse(box(400, 300, 40), cylinder(30, depth, (200, 150, 40))), 400 * 300 * 40 + math.pi * 900 * depth))
for i, width in enumerate((0.02, 0.04)):
    shapes.append((f"slot-{i}", cut(box(500, 400, 100), box(200, width, 61, (100, 180, 40))), 500 * 400 * 100 - 200 * width * 60))
    shapes.append((f"ledge-{i}", fuse(cylinder(200, 50), cylinder(200 - width, 10, (0, 0, 50))), math.pi * 40000 * 50 + math.pi * (200 - width) ** 2 * 10))
    shapes.append((f"chamfer-{i}", prism([(0, 0), (600, 0), (600, 100 - width), (600 - width, 100), (0, 100)], 100), (600 * 100 - width * width / 2) * 100))
    shapes.append((f"wedge-{i}", prism([(0, 0), (500, 0), (500, width)], 80), 500 * width / 2 * 80))
    shapes.append((f"kink-{i}", prism([(0, 0), (500, 0), (500, 100), (250, 100), (250, 100 - width), (0, 100 - width)], 60), (500 * 100 - 250 * width) * 60))
for i, radius in enumerate((0.02, 0.035)):
    plain = box(600, 200, 100)
    shapes.append((f"fillet-{i}", fillet(plain, radius), None))
for name in ("pocket-0", "slot-0", "ledge-0", "chamfer-0", "plate-1", "fillet-0"):
    shape, formula = next((s, f) for n, s, f in shapes if n == name)
    shapes.append((name + "-tipped", turned(shape), formula))
    shapes.append((name + "-far", move(shape, 120000, -45000, 8000), formula))


def thin_bounds(text):
    """Ids of the bound entities of faces whose corners span less than 0.2 mm one way."""
    items = {}
    for entry in text.split(";"):
        found = re.match(r"\s*#(\d+)\s*=\s*(.*)", entry, re.S)
        if found:
            items[int(found.group(1))] = found.group(2)
    refs = lambda i: [int(x) for x in re.findall(r"#(\d+)", items[i])]
    def points(i, seen):
        body = items[i]
        if body.startswith("CARTESIAN_POINT"):
            seen.append([float(x) for x in re.findall(r"[-+0-9.Ee]+", body.split("(", 2)[2])][:3])
        elif body.startswith("VERTEX_POINT"):
            points(refs(i)[0], seen)
        elif body.startswith("EDGE_CURVE"):
            points(refs(i)[0], seen)
            points(refs(i)[1], seen)
        elif body.startswith(("ORIENTED_EDGE", "EDGE_LOOP", "FACE_BOUND", "FACE_OUTER_BOUND")):
            for r in refs(i):
                points(r, seen)
    found = []
    for i, body in items.items():
        if not body.startswith("ADVANCED_FACE"):
            continue
        bounds = [r for r in refs(i) if items[r].startswith(("FACE_BOUND", "FACE_OUTER_BOUND"))]
        seen = []
        for b in bounds:
            points(b, seen)
        if len(seen) < 2:
            continue
        lo = min(seen)
        far = max(seen, key=lambda p: math.dist(p, lo))
        other = max(seen, key=lambda p: math.dist(p, far))
        long = math.dist(other, far)
        if long == 0:
            continue
        along = [(b - a) / long for a, b in zip(far, other)]
        width = 0.0
        for p in seen:
            d = [b - a for a, b in zip(far, p)]
            t = sum(x * y for x, y in zip(d, along))
            width = max(width, math.sqrt(max(0.0, sum(x * x for x in d) - t * t)))
        corners = {tuple(round(x, 6) for x in p) for p in seen}
        if 0 < width < 0.2 or (len(corners) == 2 and long < 0.2):
            found.append(bounds)
    return found, items


def flipped(text, which):
    """The same file with every bound of one thin face written the wrong way round."""
    found, items = thin_bounds(text)
    if which >= len(found):
        return None
    for b in found[which]:
        pattern = re.compile(r"(#%d\s*=\s*FACE_(?:OUTER_)?BOUND\s*\(\s*'[^']*'\s*,\s*#\d+\s*,\s*)\.([TF])\." % b)
        text, count = pattern.subn(lambda m: m.group(1) + (".F." if m.group(2) == "T" else ".T."), text, 1)
        if count != 1:
            return None
    return text


rows = []


def row(name, kind, volume_, valid_, faces_, formula):
    rows.append({"id": name, "file": name + ".step", "kind": kind, "volume": volume_,
                 "valid": valid_, "faces": faces_, "formula": formula})


for name, shape, formula in shapes:
    path = os.path.join(out, name + ".step")
    write_step(shape, path)
    truth = formula if formula is not None else volume(shape)
    row(name, "thin", truth, valid(shape), faces(shape), formula)
    text = open(path).read()
    for which in (0, 1):
        wrong = flipped(text, which)
        if wrong is not None:
            open(os.path.join(out, f"{name}-flip{which}.step"), "w").write(wrong)
            row(f"{name}-flip{which}", "thin-flipped", truth, True, faces(shape), formula)
    if name.endswith("tipped"):
        for digits in (5, 6):
            open(os.path.join(out, f"{name}-care-{digits}.step"), "w").write(shorten(text, digits))
            row(f"{name}-care-{digits}", f"thin-careless-{digits}", truth, False, faces(shape), formula)

# The same kinds of face on parts of a few millimetres, where they are under a micrometre or near it.
def scaled(shape, by):
    trsf = gp_Trsf()
    trsf.SetScale(gp_Pnt(0, 0, 0), by)
    return BRepBuilderAPI_Transform(shape, trsf, True).Shape()


wanted = ("plate-0", "plate-1", "plate-3", "pocket-0", "slot-0", "ledge-0", "chamfer-0", "wedge-0", "step-0", "fillet-0")
for by in (0.01, 0.003):
    for name in wanted:
        shape, formula = next((s, f) for n, s, f in shapes if n == name)
        small = scaled(shape, by)
        label = f"{name}-x{by}".replace(".", "p")
        path = os.path.join(out, label + ".step")
        write_step(small, path)
        truth = formula * by ** 3 if formula is not None else volume(shape) * by ** 3
        row(label, "thin-small", truth, valid(small), faces(small), truth)
        text = open(path).read()
        for which in (0, 1):
            wrong = flipped(text, which)
            if wrong is not None:
                open(os.path.join(out, f"{label}-flip{which}.step"), "w").write(wrong)
                row(f"{label}-flip{which}", "thin-small-flipped", truth, True, faces(small), truth)

with open(os.path.join(out, "manifest.jsonl"), "w") as handle:
    for item in rows:
        handle.write(json.dumps(item) + "\n")
print("files", len(rows), "flipped", sum(1 for r in rows if "flip" in r["id"]))
