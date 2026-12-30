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


def spline_cap(width, length, height, cols, rows):
    """A block whose top is a spline, so the file has a freeform face."""
    knots_u = [i / (cols - 1) for i in range(cols)]
    knots_v = [i / (rows - 1) for i in range(rows)]
    points = TColgp_Array2OfPnt(1, cols, 1, rows)
    for i, u in enumerate(knots_u):
        for j, v in enumerate(knots_v):
            lift = 0.15 * height * math.sin(math.pi * u) * math.sin(math.pi * v)
            points.SetValue(i + 1, j + 1, gp_Pnt(u * width, v * length, height + lift))
    uk = TColStd_Array1OfReal(1, cols)
    um = TColStd_Array1OfInteger(1, cols)
    vk = TColStd_Array1OfReal(1, rows)
    vm = TColStd_Array1OfInteger(1, rows)
    for i, value in enumerate(knots_u):
        uk.SetValue(i + 1, value)
        um.SetValue(i + 1, 2 if i in (0, cols - 1) else 1)
    for j, value in enumerate(knots_v):
        vk.SetValue(j + 1, value)
        vm.SetValue(j + 1, 2 if j in (0, rows - 1) else 1)
    surface = Geom_BSplineSurface(points, uk, vk, um, vm, 1, 1)
    face = BRepBuilderAPI_MakeFace(surface, 1e-7).Face()
    return BRepPrimAPI_MakePrism(face, gp_Vec(0, 0, -(height + 1))).Shape()


def egg(radius, height):
    points = TColgp_Array1OfPnt(1, 6)
    radii = [0, radius * 0.55, radius, radius * 0.85, radius * 0.35, 0]
    for i, radial in enumerate(radii):
        points.SetValue(i + 1, gp_Pnt(radial, 0, height * i / 5))
    curve = GeomAPI_PointsToBSpline(points).Curve()
    edge = BRepBuilderAPI_MakeEdge(curve).Edge()
    axis_edge = BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, height), gp_Pnt(0, 0, 0)).Edge()
    wire = BRepBuilderAPI_MakeWire(edge, axis_edge).Wire()
    face = BRepBuilderAPI_MakeFace(wire).Face()
    return BRepPrimAPI_MakeRevol(face, gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), True).Shape()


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


rows = []


def keep(name, shape, kind, formula=None, text=None):
    try:
        _keep(name, shape, kind, formula, text)
    except Exception as error:
        print("skip", name, type(error).__name__, str(error)[:120])


def _keep(name, shape, kind, formula=None, text=None):
    path = os.path.join(out, name + ".step")
    if text is None:
        write_step(shape, path)
        measure = shape
    else:
        open(path, "w").write(text)
        try:
            measure = read_step(path)
        except Exception as error:
            rows.append({"id": name, "file": name + ".step", "kind": kind, "volume": None,
                         "valid": False, "faces": None, "formula": formula, "read": str(error)[:80]})
            print("kept unread", name)
            return
    occ = volume(measure)
    if formula is not None and abs(occ - formula) > 1e-4 * max(1.0, abs(formula)):
        print("formula off", name, occ, formula)
    rows.append({
        "id": name,
        "file": name + ".step",
        "kind": kind,
        "volume": occ,
        "valid": valid(measure),
        "faces": faces(measure),
        "formula": formula,
    })
    print("kept", name, f"{occ:.6g}", rows[-1]["faces"])


def digits_of(value, count):
    return float(f"{value:.{count}g}")


# Analytic solids whose sizes are written with 4, 5 or 6 digits.
kinds = ("box", "cylinder", "cone", "frustum", "sphere", "torus")
for index, kind in enumerate(kinds):
    for count in (4, 5, 6):
        scale = digits_of(12 + index * 1.7 + count * 0.13, count)
        if kind == "box":
            a, b, c = scale, digits_of(scale * 0.7, count), digits_of(scale * 0.4, count)
            shape, formula = box(a, b, c), a * b * c
        elif kind == "cylinder":
            radius, height = digits_of(scale * 0.3, count), scale
            shape, formula = cylinder(radius, height), math.pi * radius * radius * height
        elif kind == "cone":
            radius, height = digits_of(scale * 0.45, count), scale
            shape, formula = cone(radius, 0, height), math.pi * radius * radius * height / 3
        elif kind == "frustum":
            bottom, top, height = digits_of(scale * 0.5, count), digits_of(scale * 0.2, count), scale
            shape = cone(bottom, top, height)
            formula = math.pi * height / 3 * (bottom * bottom + bottom * top + top * top)
        elif kind == "sphere":
            radius = digits_of(scale * 0.35, count)
            shape, formula = sphere(radius), 4 / 3 * math.pi * radius ** 3
        else:
            major, minor = digits_of(scale * 0.4, count), digits_of(scale * 0.12, count)
            shape = torus(major, minor)
            formula = 2 * math.pi * major * math.pi * minor * minor
        keep(f"{kind}-d{count}-{index}", shape, f"digits-{count}", formula)
        keep(f"{kind}-d{count}-shift-{index}", move(shape, digits_of(3.1, count), 0, 0), f"digits-{count}", formula)
        bored = cut(shape, cylinder(max(scale * 0.08, 0.2), scale * 3, (0, 0, -scale), (0, 0, 1)))
        keep(f"{kind}-d{count}-bore-{index}", bored, f"digits-{count}")

# Poles and cones, including a bore that nearly reaches the tip.
for i, (bottom, top, height) in enumerate(((10, 0, 25), (8, 0, 40), (15, 0.2, 18), (6, 0, 9))):
    keep(f"pole-cone-{i}", cone(bottom, top, height), "pole")
keep("pole-sphere", sphere(11), "pole")
keep("pole-torus", torus(14, 4), "pole")
keep("pole-bored", cut(cone(12, 0, 30), cylinder(1.5, 40, (0, 0, -5))), "pole")
keep("pole-cross", cut(cone(10, 0, 28), cylinder(2, 40, (0, -15, 10), (0, 1, 0))), "pole")

# Tiny and huge, and the same shapes far from the origin.
for i, size in enumerate((1e-3, 2.5e-3, 0.01, 0.08)):
    keep(f"tiny-box-{i}", box(size, size * 1.3, size * 0.7), "tiny", size * size * 1.3 * size * 0.7)
    keep(f"tiny-cyl-{i}", cylinder(size * 0.4, size), "tiny")

# Own solids from 0.0001 mm to 0.01 mm. The proportions are not the product test.
for i, size in enumerate((0.0001, 0.0004, 0.001, 0.004, 0.01)):
    length, depth = size * 1.15, size * 0.62
    keep(f"own-box-{i}", box(size, length, depth), "own-small", size * length * depth)
    radius, height = size * 0.35, size * 1.6
    keep(f"own-cyl-{i}", cylinder(radius, height), "own-small", math.pi * radius * radius * height)
    bottom, top, cone_h = size * 0.55, size * 0.2, size * 1.25
    keep(
        f"own-cone-{i}",
        cone(bottom, top, cone_h),
        "own-small",
        math.pi * cone_h / 3 * (bottom * bottom + bottom * top + top * top),
    )
    major, minor = size * 1.8, size * 0.4
    keep(
        f"own-ring-{i}",
        torus(major, minor),
        "own-small",
        2 * math.pi * major * math.pi * minor * minor,
    )


def beside(name, extras, extra_volume):
    """A large block, two real plates, and one small solid clear of both."""
    block = 70.0 * 45.0 * 28.0
    wall = 16.0 * 11.0 * 0.02
    sliver = 16.0 * 11.0 * 0.001
    shapes = [
        box(70, 45, 28),
        box(16, 11, 0.02, origin=(80, 0, 0)),
        box(16, 11, 0.001, origin=(80, 16, 0)),
    ]
    shapes.extend(extras)
    keep(name, compound(shapes), "own-beside", block + wall + sliver + extra_volume)


beside(
    "own-beside-box",
    [box(0.0002, 0.00023, 0.00014, origin=(230, 0, 0))],
    0.0002 * 0.00023 * 0.00014,
)
beside(
    "own-beside-cyl",
    [cylinder(0.00014, 0.00064, origin=(230, 10, 0))],
    math.pi * 0.00014 * 0.00014 * 0.00064,
)
beside(
    "own-beside-cone",
    [cone(0.0055, 0.002, 0.0125, origin=(230, 20, 0))],
    math.pi * 0.0125 / 3 * (0.0055 ** 2 + 0.0055 * 0.002 + 0.002 ** 2),
)
beside(
    "own-beside-ring",
    [torus(0.018, 0.004, origin=(230, 30, 0))],
    2 * math.pi * 0.018 * math.pi * 0.004 * 0.004,
)

for i, size in enumerate((2e4, 8e4)):
    keep(f"huge-box-{i}", box(size, size * 0.5, size * 0.25), "huge")
    keep(f"huge-cone-{i}", cone(size * 0.2, 0, size * 0.3), "huge")
for i, (x, y, z) in enumerate(((1e5, -2e4, 3e3), (-5e5, 1e5, -8e4), (1e6, 1e6, 1e6))):
    keep(f"far-box-{i}", move(box(20, 14, 9), x, y, z), "far", 20 * 14 * 9)
    keep(f"far-cone-{i}", move(cone(8, 0, 22), x, y, z), "far")
    keep(f"far-sphere-{i}", move(sphere(6), x, y + 30, z), "far")

# Several solids in one file.
for i, count in enumerate((3, 5, 8, 12)):
    shapes = [move(box(4, 3, 2), n * 9, (n % 3) * 6, 0) for n in range(count)]
    shapes.append(move(sphere(2.5), 0, 20, 4))
    keep(f"many-{count}", compound(shapes), "many")
keep("many-mixed", compound([
    box(10, 8, 6), move(cone(4, 0, 12), 20, 0, 0), move(torus(6, 1.5), 40, 0, 0),
    move(cylinder(3, 10), 0, 16, 0), move(sphere(3), 16, 16, 0),
]), "many")

# Freeform faces.
for i, (cols, grid_rows) in enumerate(((4, 4), (5, 3), (6, 6), (3, 7))):
    try:
        keep(f"free-cap-{i}", spline_cap(30 + i, 22, 8 + i, cols, grid_rows), "freeform")
    except Exception as error:
        print("skip free", i, error)
for i, (radius, height) in enumerate(((8, 24), (5, 18), (12, 30))):
    try:
        keep(f"free-egg-{i}", egg(radius, height), "freeform")
    except Exception as error:
        print("skip egg", i, error)

# A bore, a blind hole and a slanted rod, then the file's points and directions shortened.
bases = []
bases.append(("bored", cut(box(40, 30, 20), cylinder(6, 40, (20, 15, -8)))))
bases.append(("blind", cut(box(36, 24, 16), cylinder(4, 9, (18, 12, 8)))))
bases.append(("slant", cut(box(40, 28, 18), cylinder(5, 80, (20, 14, -20), (0.2, -0.1, 1)))))
for name, shape in bases:
    if shape is None:
        continue
    keep(name + "-clean", shape, "clean")
    path = os.path.join(out, name + "-clean.step")
    original = open(path).read()
    for count in (4, 5, 6):
        keep(f"{name}-care-{count}", shape, f"careless-{count}", text=shorten(original, count))

# An arc and its chord, turned about the chord, then the file's directions shortened.
try:
    radius, half = 15.0, 12.0
    inside = math.sqrt(radius * radius - half * half)
    circle = gp_Circ(gp_Ax2(gp_Pnt(-inside, 0, 0), gp_Dir(0, 1, 0), gp_Dir(1, 0, 0)), radius)
    arc = BRepBuilderAPI_MakeEdge(circle, gp_Pnt(0, 0, -half), gp_Pnt(0, 0, half)).Edge()
    chord = BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, -half), gp_Pnt(0, 0, half)).Edge()
    face = BRepBuilderAPI_MakeFace(BRepBuilderAPI_MakeWire(arc, chord).Wire()).Face()
    turned = BRepPrimAPI_MakeRevol(face, gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), True).Shape()
    turned = move(turned, 80, -45, 12)
    keep("spindle-clean", turned, "turned")
    original = open(os.path.join(out, "spindle-clean.step")).read()
    for count in (4, 5, 6):
        keep(f"spindle-care-{count}", turned, f"turned-{count}", text=shorten(original, count))
    trsf = gp_Trsf()
    trsf.SetRotation(gp_Ax1(gp_Pnt(80, -45, 12), gp_Dir(1, 2, 3)), 0.4)
    tipped = BRepBuilderAPI_Transform(turned, trsf, True).Shape()
    keep("spindle-tipped", tipped, "turned")
    original = open(os.path.join(out, "spindle-tipped.step")).read()
    for count in (4, 5, 6):
        keep(f"spindle-tipped-care-{count}", tipped, f"turned-{count}", text=shorten(original, count))
except Exception as error:
    print("skip spindle", type(error).__name__, error)

# A cone and a sphere written as the only bodies, already used above, plus a
# freeform solid moved far away and a tiny cone with a pole.
try:
    far_free = move(spline_cap(16, 12, 5, 4, 4), 2.5e5, -1.5e5, 8000)
    keep("free-far", far_free, "freeform")
except Exception as error:
    print("skip free-far", error)
keep("tiny-pole", cone(0.02, 0, 0.05), "tiny")
keep("huge-far", move(box(3000, 2000, 1000), 1e6, 0, 0), "huge")

manifest = os.path.join(out, "manifest.jsonl")
with open(manifest, "w") as handle:
    for row in rows:
        handle.write(json.dumps(row) + "\n")
print("files", len(rows))
if len(rows) < 100:
    raise SystemExit(f"only {len(rows)} files")
