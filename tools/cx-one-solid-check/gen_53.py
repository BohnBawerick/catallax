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



from OCP.BRepBuilderAPI import BRepBuilderAPI_MakePolygon
from OCP.GC import GC_MakeArcOfCircle


def lens(length, sag, height):
    """Two circle arcs a hair apart: a face that narrows to nothing at both ends."""
    a, b = gp_Pnt(0, 0, 0), gp_Pnt(length, 0, 0)
    up = BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(a, gp_Pnt(length / 2, sag, 0), b).Value()).Edge()
    down = BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(b, gp_Pnt(length / 2, -sag, 0), a).Value()).Edge()
    wire = BRepBuilderAPI_MakeWire(up, down).Wire()
    return BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(wire).Face(), gp_Vec(0, 0, height)).Shape()


def scaled(shape, by):
    trsf = gp_Trsf()
    trsf.SetScale(gp_Pnt(0, 0, 0), by)
    return BRepBuilderAPI_Transform(shape, trsf, True).Shape()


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


shapes = []
for k, (w, a, b) in enumerate(((0.0002, 8.0, 5.0), (0.0005, 12.0, 6.0), (0.001, 18.0, 4.0), (0.003, 6.0, 6.0),
                               (0.01, 900.0, 400.0), (0.05, 1500.0, 700.0), (0.0002, 600.0, 300.0), (0.001, 1100.0, 90.0))):
    # A plate, a wedge whose faces narrow to nothing, a needle of two tapers, a lens of two arcs.
    shapes.append((f"plate{k}", box(a, b, w), a * b * w))
    shapes.append((f"wedge{k}", prism([(0, 0), (a, 0), (0, w)], b), a * w / 2 * b))
    shapes.append((f"needle{k}", prism([(0, 0), (a / 2, -w / 2), (a, 0), (a / 2, w / 2)], b), a * w / 2 * b))
    try:
        shapes.append((f"lens{k}", lens(a, w / 2, b), None))
    except Exception as error:
        print("skip lens", k, type(error).__name__)
    shapes.append((f"ramp{k}", prism([(0, 0), (a, 0), (a, b / 2), (0, b / 2 - w)], b / 3), (a * b / 2 - a * w / 2) * b / 3))
for name in ("plate2", "wedge3", "needle4", "ramp5", "wedge6"):
    shape, formula = next((s, f) for n, s, f in shapes if n == name)
    shapes.append((name + "-turned", turned(shape), formula))
    shapes.append((name + "-far", move(turned(shape), 3.1e5, -2.2e5, 9.0e4), formula))

rows = []


def row(name, kind, volume_, valid_, faces_, formula):
    rows.append({"id": name, "file": name + ".step", "kind": kind, "volume": volume_,
                 "valid": valid_, "faces": faces_, "formula": formula})


for name, shape, formula in shapes:
    path = os.path.join(out, name + ".step")
    write_step(shape, path)
    truth = formula if formula is not None else volume(shape)
    row(name, "thin-new", truth, valid(shape), faces(shape), formula)
    text = open(path).read()
    for which in (0, 1, 2):
        wrong = flipped(text, which)
        if wrong is not None:
            open(os.path.join(out, f"{name}-flip{which}.step"), "w").write(wrong)
            row(f"{name}-flip{which}", "thin-new-flipped", truth, True, faces(shape), formula)

with open(os.path.join(out, "manifest.jsonl"), "w") as handle:
    for item in rows:
        handle.write(json.dumps(item) + "\n")
print("files", len(rows), "flipped", sum(1 for r in rows if "flip" in r["id"]))
