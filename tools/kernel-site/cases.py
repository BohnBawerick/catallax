#!/usr/bin/env python3
"""Fixed capability cases for the kernel site comparison.

Every case is declared before the run. A case counts only when the kernel's
output passes the outside check recorded here: a closed-form volume, a stored
reference volume from the repository's fillet corpus, a section or drawing
length, or a stated measurement enclosure that contains the formula. The
adapters in measure.py only translate these fixed definitions to each tool.
"""
from __future__ import annotations

import json
import math
from fractions import Fraction
from pathlib import Path

PI = math.pi

# Public inputs. The STEP files are edge-corner/injection-moulded public parts
# already used by tools/guard/list; the repository fixtures are in this tree.
PUBLIC_STEP = {
    "nir-002": {
        "url": "https://raw.githubusercontent.com/Houraiji9/nirvana-phoenix/467b8b9ab4af63ef9c360819c3a9cdc2702caea6/cad/parts/NV-BA-02_Foot_gold_band.step",
        "sha256": "773603a5f0e311eb4656cbf6970022d02c38878e581cd81046efc9847c20d2c2",
        "volume": 165.8732647,
    },
    "nir-089": {
        "url": "https://raw.githubusercontent.com/Houraiji9/nirvana-phoenix/467b8b9ab4af63ef9c360819c3a9cdc2702caea6/cad/parts/NV-HW-32_Dowel_pin_3x25.step",
        "sha256": "88b77c49bfb3ebda8697df616b646f6bde4a5534a1ea6b6db27679d0a7f2570c",
        "volume": 175.6498487,
    },
    "fin-002": {
        "url": "https://raw.githubusercontent.com/Eric-Ness/fingerboard-pool-bowl/a6f334b390e0fb6f7af46fa6918b45239ee2be49/step/edge-corner.step",
        "sha256": "b0c4087f18540cd2bd5909cb659c752ba93d1eea48bbe19036213113dbed30f4",
        "volume": 8454.607862,
    },
}


def _poly_mul(a, b):
    out = [0.0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def _poly_pow(a, n):
    out = [1.0]
    for _ in range(n):
        out = _poly_mul(out, a)
    return out


def _integrate_poly(p, lo=0.0, hi=1.0):
    total = 0.0
    for i, c in enumerate(p):
        total += c * (hi ** (i + 1) - lo ** (i + 1)) / (i + 1)
    return total


def bezier_integrals(points):
    """Area and first x-moment of a closed loop of lines and quadratic/cubic
    Bezier spans. `points` is a list of (kind, control_points) segments in
    order where each segment's first control is the previous end."""
    # Build path segments from a loop described by vertices and spans.
    area2 = 0.0
    xmoment = 0.0  # 2 * integral x dA = integral x^2 dy
    for kind, ctrl in points:
        xs = [p[0] for p in ctrl]
        ys = [p[1] for p in ctrl]
        if kind == "line":
            x0, y0 = ctrl[0]
            x1, y1 = ctrl[1]
            area2 += x0 * y1 - x1 * y0
            xmoment += (x1 ** 3 - x0 ** 3) / 3.0 * (y1 - y0) / (x1 - x0) if x1 != x0 else x0 * x0 * (y1 - y0)
            continue
        # Bezier x(t), y(t)
        # x dy - y dx integrated, and x^2 dy.
        # Compute polynomials in t.
        # Bernstein to power basis via sampling? closed forms for degree 2/3.
        if kind == "quad":
            x = [xs[0], 2 * (xs[1] - xs[0]), xs[0] - 2 * xs[1] + xs[2]]
            y = [ys[0], 2 * (ys[1] - ys[0]), ys[0] - 2 * ys[1] + ys[2]]
        elif kind == "cubic":
            x = [xs[0],
                 3 * (xs[1] - xs[0]),
                 3 * (xs[0] - 2 * xs[1] + xs[2]),
                 -xs[0] + 3 * xs[1] - 3 * xs[2] + xs[3]]
            y = [ys[0],
                 3 * (ys[1] - ys[0]),
                 3 * (ys[0] - 2 * ys[1] + ys[2]),
                 -ys[0] + 3 * ys[1] - 3 * ys[2] + ys[3]]
        else:
            raise ValueError(kind)
        dx = [i * c for i, c in enumerate(x)][1:]
        dy = [i * c for i, c in enumerate(y)][1:]
        area2 += _integrate_poly(
            [a - b for a, b in zip(_poly_mul(x, dy), _poly_mul(y, dx))]
        )
        xmoment += _integrate_poly(_poly_mul(_poly_pow(x, 2), dy))
    return area2 / 2.0, xmoment / 2.0


def g2_edge_removed_area(r=1.0, fullness=1.0):
    """Area removed by Catallax's curvature-continuous edge blend between two
    square planes, from its quintic section in RECIPE.md section 4.5.3."""
    alpha = PI / 2.0
    s = r / math.tan(alpha / 2.0)
    t = 2 * s * math.sin(alpha / 2.0) / (1 + 2 * math.sin(alpha / 2.0))
    lam = 6 * fullness * math.sin(alpha / 2.0) / (5 * (1 + 2 * math.sin(alpha / 2.0)))
    lam = math.floor(lam * 2 ** 52) / 2 ** 52
    # a=(r,0), b=(0,r), p=(0,0)
    a = (r, 0.0)
    b = (0.0, r)
    p = (0.0, 0.0)
    controls = [
        a,
        (a[0] + lam * (p[0] - a[0]), a[1] + lam * (p[1] - a[1])),
        (a[0] + 2 * lam * (p[0] - a[0]), a[1] + 2 * lam * (p[1] - a[1])),
        (b[0] + 2 * lam * (p[0] - b[0]), b[1] + 2 * lam * (p[1] - b[1])),
        (b[0] + lam * (p[0] - b[0]), b[1] + lam * (p[1] - b[1])),
        b,
    ]
    # Closed loop: Bezier a->b, then b->p->a straight lines.
    path = [("quintic", controls), ("line", [b, p]), ("line", [p, a])]
    # Evaluate area through Green's theorem; support quintic explicitly.
    area2 = 0.0
    for kind, ctrl in path:
        if kind == "line":
            (x0, y0), (x1, y1) = ctrl
            area2 += x0 * y1 - x1 * y0
        else:
            n = len(ctrl) - 1
            xs = [c[0] for c in ctrl]
            ys = [c[1] for c in ctrl]
            # Bernstein degree n to power basis via de Casteljau values at
            # binomial expansion.
            def power_basis(vals):
                d = len(vals) - 1
                coeff = [0.0] * (d + 1)
                for i, v in enumerate(vals):
                    # B_i^d(t) = C(d,i) t^i (1-t)^(d-i)
                    weird = [1.0]
                    for _ in range(i):
                        weird = _poly_mul(weird, [0.0, 1.0])
                    for _ in range(d - i):
                        weird = _poly_mul(weird, [1.0, -1.0])
                    c = math.comb(d, i) * v
                    for j, k in enumerate(weird):
                        coeff[j] += c * k
                return coeff
            x = power_basis(xs)
            y = power_basis(ys)
            dx = [i * c for i, c in enumerate(x)][1:]
            dy = [i * c for i, c in enumerate(y)][1:]
            area2 += _integrate_poly(
                [a - b for a, b in zip(_poly_mul(x, dy), _poly_mul(y, dx))]
            )
    return abs(area2) / 2.0


def twist_bbox(angle_deg, size=(10.0, 10.0, 100.0), offset=(-5.0, -5.0, 0.0)):
    xs = []
    ys = []
    zs = []
    L = size[2]
    for ix in (0, 1):
        for iy in (0, 1):
            for iz in range(101):
                z = iz / 100.0 * L
                x = offset[0] + (size[0] if ix else 0.0)
                y = offset[1] + (size[1] if iy else 0.0)
                theta = math.radians(angle_deg) * z / L
                xs.append(x * math.cos(theta) - y * math.sin(theta))
                ys.append(x * math.sin(theta) + y * math.cos(theta))
                zs.append(z)
    return [min(xs), min(ys), min(zs), max(xs), max(ys), max(zs)]


def bend_bbox(radius, size=(30.0, 2.0, 20.0), offset=(-15.0, 19.0, 0.0)):
    xs = []
    ys = []
    zs = []
    for ix in range(31):
        x = offset[0] + size[0] * ix / 30.0
        for iy in range(9):
            y = offset[1] + size[1] * iy / 8.0
            for iz in range(21):
                z = offset[2] + size[2] * iz / 20.0
                u = y
                v = -x
                xs.append(-u * math.sin(v / radius))
                ys.append(u * math.cos(v / radius))
                zs.append(z)
    return [min(xs), min(ys), min(zs), max(xs), max(ys), max(zs)]


# ---------------------------------------------------------------- definitions

LINES = [
    ("open", "Open STEP and IGES"),
    ("save", "Save STEP and IGES another program reads"),
    ("opened", "Edit an opened part, including loose corners and moved faces"),
    ("booleans", "Cut, unite and drill holes"),
    ("rounds", "Round edges: one radius, changing radius, smooth"),
    ("corners", "Rounds where edges meet"),
    ("hollow", "Hollow and thicken"),
    ("draft", "Draft an extrusion"),
    ("deform", "Bend and twist"),
    ("loft", "Lofts, sweeps, springs and threads"),
    ("freeform", "Freeform spline and ellipse shapes"),
    ("views", "Sections and drawings with hidden lines"),
    ("weight", "Weight with a stated error"),
]

L1 = "open"
L2 = "save"
L3 = "opened"
L4 = "booleans"
L5 = "rounds"
L6 = "corners"
L7 = "hollow"
L8 = "draft"
L9 = "deform"
L10 = "loft"
L11 = "freeform"
L12 = "views"
L13 = "weight"

G2_AREA = g2_edge_removed_area(1.0, 1.0)
BOX_ALL = 18 * 18 * 8 + 2 * (18 * 18 + 18 * 8 + 18 * 8) + PI * (18 + 18 + 8) + 4.0 / 3.0 * PI
TOP_LOOP = 4000.0 - 220.0 / 3.0 + 18.0 * PI
L_CONCAVE = 2500.0 + 20.0 * (1.0 - PI / 4.0)
CYL_RIM = 250.0 * PI - 2.0 * PI * (25.0 / 6.0 - PI)

# Profile for freeform revolve: rectangle x in [5,7], y in [-5,5] with a
# quadratic bulge on the outer side out to x=8 at y=0.
_REV_AREA, _REV_XMOMENT = bezier_integrals([
    ("line", [(5.0, -5.0), (7.0, -5.0)]),
    ("quad", [(7.0, -5.0), (8.0, 0.0), (7.0, 5.0)]),
    ("line", [(7.0, 5.0), (5.0, 5.0)]),
    ("line", [(5.0, 5.0), (5.0, -5.0)]),
])
REVOLVE_VOLUME = abs(2.0 * PI * _REV_XMOMENT)

# Bezier arch extrusion areas: line bottom + Bezier closing to start.
_ARCH1_AREA, _ = bezier_integrals([
    ("line", [(0.0, 0.0), (20.0, 0.0)]),
    ("cubic", [(20.0, 0.0), (20.0, 10.0), (0.0, 10.0), (0.0, 0.0)]),
])
_ARCH2_AREA, _ = bezier_integrals([
    ("line", [(0.0, 0.0), (20.0, 0.0)]),
    ("cubic", [(20.0, 0.0), (20.0, 15.0), (0.0, 15.0), (0.0, 0.0)]),
])
_ARCH3_AREA, _ = bezier_integrals([
    ("line", [(0.0, 0.0), (20.0, 0.0)]),
    ("quad", [(20.0, 0.0), (10.0, 12.0), (0.0, 0.0)]),
])


def case(id, line, title, kind, params, expected, *, method, tol_rel=1e-4, tol_abs=0.0):
    return {
        "id": id,
        "line": line,
        "title": title,
        "kind": kind,
        "params": params,
        "expected": expected,
        "truth": {"method": method, "tol_rel": tol_rel, "tol_abs": tol_abs},
    }


def _box_case(id, line, title, size, **kw):
    return case(id, line, title, "box", {"size": list(size)}, size[0] * size[1] * size[2], **kw)


CASES = []

# L1: opening files. Public STEP volumes come from tools/guard/list truth; IGES
# fixtures are repository files measured by their declared dimensions.
CASES += [
    case("open-step-nir002", L1, "Open a public STEP part (nir-002)", "open_file",
         {"source": "public:nir-002", "format": "step"},
         PUBLIC_STEP["nir-002"]["volume"],
         method="tools/guard/list open truth (OpenCASCADE on the same public file)", tol_rel=0.001),
    case("open-step-nir089", L1, "Open a public STEP part (nir-089)", "open_file",
         {"source": "public:nir-089", "format": "step"},
         PUBLIC_STEP["nir-089"]["volume"],
         method="tools/guard/list open truth (OpenCASCADE on the same public file)", tol_rel=0.001),
    case("open-step-fin002", L1, "Open a public STEP part (fin-002)", "open_file",
         {"source": "public:fin-002", "format": "step"},
         PUBLIC_STEP["fin-002"]["volume"],
         method="tools/guard/list open truth (OpenCASCADE on the same public file)", tol_rel=0.001),
    case("open-iges-box", L1, "Open an IGES box", "open_file",
         {"source": "repo:crates/catallax-import/tests/fixtures/iges/occt-box.igs", "format": "iges"},
         30.0, method="box 2 x 3 x 5 mm", tol_rel=1e-3),
    case("open-iges-cylinder", L1, "Open an IGES cylinder", "open_file",
         {"source": "repo:crates/catallax-import/tests/fixtures/iges/occt-cylinder.igs", "format": "iges"},
         63.0 * PI, method="cylinder radius 3, height 7 mm", tol_rel=1e-3),
]

# L2: save STEP and IGES that an outside reader opens. Each case asks for both.
export_solids = [
    ("export-box", "Save a box", {"type": "box", "size": [20, 10, 5]}, 1000.0, "box 20 x 10 x 5"),
    ("export-cylinder", "Save a cylinder", {"type": "cylinder", "radius": 5, "height": 10}, 250.0 * PI, "cylinder r5 h10"),
    ("export-sphere", "Save a sphere", {"type": "sphere", "radius": 4}, 256.0 * PI / 3.0, "sphere r4"),
    ("export-cone", "Save a cone frustum", {"type": "cone", "r1": 6, "r2": 2, "height": 9}, 156.0 * PI, "frustum r6 to r2 h9"),
    ("export-torus", "Save a torus", {"type": "torus", "major": 6, "minor": 2}, 48.0 * PI * PI, "torus R6 r2"),
]
for id, title, spec, vol, method in export_solids:
    CASES.append(case(id, L2, title, "export_files", {"solid": spec}, vol, method=method, tol_rel=1e-3))

# L3: loose opened parts and a moved face.
CASES += [
    case("loose-rod-hole", L3, "Open a rod with loose corners and drill it", "loose_edit",
         {"file": "crates/catallax-import/tests/fixtures/rod-loose-corner-occt.step",
          "op": "cylinder_cut", "radius": 2.0, "height": 26.0, "base": [0, 0, -3], "axis": [0, 0, 1]},
         PI * 10 ** 2 * 20 - PI * 2 ** 2 * 20,
         method="nominal rod r10 h20 less a r2 through hole; loose corner is 0.003 mm", tol_rel=0.005),
    case("loose-plate-hole", L3, "Open a plate with loose corners and cut it", "loose_edit",
         {"file": "crates/catallax-import/tests/fixtures/plate-loose-corners.step",
          "op": "cylinder_cut", "radius": 4.0, "height": 30.0,
          "pose": {"rotation": ["1", "-1", "-1", "1"], "translation": ["56.7", "3.7", "13.9"]},
          "guard_steps": [
              {"id": "tool", "op": "cylinder", "radius": "4", "height": "30",
               "pose": {"rotation": ["1", "-1", "-1", "1"], "translation": ["56.7", "3.7", "13.9"]}},
              {"id": "cut", "op": "boolean", "kind": "subtract", "target": "part", "tool": "tool"}]},
         22554.867,
         method="plate-loose-corners test expectation, volume 22,554.867 +/- 5 mm3", tol_abs=5.0, tol_rel=0.0),
    case("move-face-box-a", L3, "Move the top face of a box 1.5 mm", "move_face",
         {"file": "tools/guard/parts/d-tool-sub-0.step", "guard_part": "d-tool-sub-0",
          "face_key": "#338", "by": 1.5, "point": [30, 20, 10], "normal": [0, 0, 1]},
         27600.0, method="box 60 x 40 x (10 + 1.5)", tol_rel=1e-4),
    case("move-face-box-b", L3, "Move the top face of another box 1.5 mm", "move_face",
         {"file": "tools/guard/parts/d-tool-uni-0.step", "guard_part": "d-tool-uni-0",
          "face_key": "#338", "by": 1.5, "point": [30, 20, 10], "normal": [0, 0, 1]},
         27600.0, method="box 60 x 40 x (10 + 1.5)", tol_rel=1e-4),
]
# A third loose edit for the same line uses the loose cone's repository test.
CASES.append(case(
    "loose-cone-cut", L3, "Open a loose cone and cut it", "loose_edit",
    {"file": "crates/catallax-features/tests/fixtures/loose-cone.step",
     "op": "box_cut", "size": [8.0, 8.0, 6.0], "translation": [1.882313, 1.919866, 7.4362],
     "guard_steps": [
         {"id": "tool", "op": "block", "size": ["8", "8", "6"],
          "pose": {"rotation": ["1", "0", "0", "0"],
                   "translation": ["1.882313", "1.919866", "7.4362"]}},
         {"id": "cut", "op": "boolean", "kind": "subtract", "target": "part", "tool": "tool"}]},
    782.17, method="tolerant_parts.rs loose-cone cut expectation (782.17 +/- 1 mm3)", tol_abs=1.0, tol_rel=0.0))

# L4: cut, unite and holes.
CASES += [
    case("cut-box-cylinder", L4, "Cut a cylinder from a box", "boolean_cut",
         {"base": {"type": "box", "size": [40, 30, 20]},
          "tool": {"type": "cylinder", "radius": 5, "height": 24, "base": [20, 15, -2]}},
         24000.0 - 500.0 * PI, method="box 40x30x20 less cylinder r5 through",
         tol_rel=1e-4),
    case("unite-boxes", L4, "Unite two overlapping boxes", "boolean_union",
         {"a": {"type": "box", "size": [20, 20, 20]},
          "b": {"type": "box", "size": [20, 20, 20], "translation": [10, 10, 10]}},
         15000.0, method="two 20 mm cubes overlapping in a 10 mm cube"),
    case("hole-through", L4, "Drill a through hole in a plate", "hole",
         {"base": {"type": "box", "size": [30, 30, 5]},
          "holes": [{"position": [15, 15, 5], "diameter": 8, "depth": "through", "direction": [0, 0, -1]}]},
         4500.0 - 80.0 * PI, method="plate 30x30x5 less r4 through hole", tol_rel=1e-4),
    case("hole-blind", L4, "Drill a blind hole in a block", "hole",
         {"base": {"type": "box", "size": [20, 20, 20]},
          "holes": [{"position": [10, 10, 20], "diameter": 8, "depth": 10, "direction": [0, 0, -1]}]},
         8000.0 - 160.0 * PI, method="block 20x20x20 less r4 x 10 blind hole", tol_rel=1e-4),
    case("hole-two", L4, "Drill two holes in a plate", "hole",
         {"base": {"type": "box", "size": [20, 20, 10]},
          "holes": [{"position": [5, 10, 10], "diameter": 4, "depth": "through", "direction": [0, 0, -1]},
                    {"position": [15, 10, 10], "diameter": 4, "depth": "through", "direction": [0, 0, -1]}]},
         4000.0 - 80.0 * PI, method="plate 20x20x10 less two r2 through holes", tol_rel=1e-4),
]

# L5: constant, variable and G2 rounds on a box/cylinder edge.
CASES += [
    case("round-const-edge", L5, "Round one box edge, radius 1 mm", "fillet",
         {"base": {"type": "box", "size": [20, 20, 10]},
          "edges": [{"roles": [{"role": "end"}, {"role": {"side": {"segment": "y_min"}}}],
                     "midpoint": [10, 0, 10]}],
          "radius": 1.0, "mode": "constant"},
         4000.0 - 20.0 * (1.0 - PI / 4.0), method="20x20x10 box less a 20 mm r1 edge strip",
         tol_rel=1e-4),
    case("round-const-rim", L5, "Round the rim of a cylinder, radius 1 mm", "fillet",
         {"base": {"type": "cylinder", "radius": 5, "height": 10},
          "edges": [{"kind": "cyl_rim", "z": 10}],
          "radius": 1.0, "mode": "constant"},
         CYL_RIM, method="cylinder r5 h10 less the Pappus rim band", tol_rel=1e-3),
    case("round-var-linear", L5, "Round an edge with radius 1 to 2 mm", "fillet",
         {"base": {"type": "box", "size": [20, 20, 10]},
          "edges": [{"roles": [{"role": "end"}, {"role": {"side": {"segment": "x_max"}}}],
                     "midpoint": [20, 10, 10], "start": [20, 0, 10], "end": [20, 20, 10]}],
          "radius": [1.0, 2.0], "mode": "variable"},
         4000.0 - 20.0 * (1 + 2 + 4) / 3.0 * (1.0 - PI / 4.0),
         method="integral of r(x)^2(1-pi/4) over 20 mm", tol_rel=1e-4),
    case("round-var-zero", L5, "Round an edge from radius 0 to 2 mm", "fillet",
         {"base": {"type": "box", "size": [20, 20, 10]},
          "edges": [{"roles": [{"role": "end"}, {"role": {"side": {"segment": "x_max"}}}],
                     "midpoint": [20, 10, 10], "start": [20, 0, 10], "end": [20, 20, 10]}],
          "radius": [0.0, 2.0], "mode": "variable"},
         4000.0 - 20.0 * (0 + 0 + 4) / 3.0 * (1.0 - PI / 4.0),
         method="integral of r(x)^2(1-pi/4) over 20 mm", tol_rel=1e-4),
    case("round-g2-edge", L5, "Round one box edge with a smooth G2 section", "fillet",
         {"base": {"type": "box", "size": [20, 20, 10]},
          "edges": [{"roles": [{"role": "end"}, {"role": {"side": {"segment": "y_min"}}}],
                     "midpoint": [10, 0, 10]}],
          "radius": 1.0, "mode": "g2"},
         4000.0 - 20.0 * G2_AREA, method="quintic G2 section area from RECIPE.md 4.5.3",
         tol_rel=1e-4),
]

# L6: rounds where edges meet.
CASES += [
    case("corners-box-all", L6, "Round all twelve edges of a box", "fillet",
         {"base": {"type": "box", "size": [20, 20, 10]}, "edges": "all",
          "radius": 1.0, "mode": "constant"},
         BOX_ALL, method="Steiner formula for a 20x20x10 box rounded r1", tol_rel=1e-3),
    case("corners-top-loop", L6, "Round the four top edges of a box", "fillet",
         {"base": {"type": "box", "size": [20, 20, 10]},
          "edges": [{"roles": [{"role": "end"}, {"role": {"side": {"segment": seg}}}],
                     "midpoint": mid}
                    for seg, mid in [("x_min", [0, 10, 10]), ("y_min", [10, 0, 10]),
                                     ("x_max", [20, 10, 10]), ("y_max", [10, 20, 10])]],
          "radius": 1.0, "mode": "constant"},
         TOP_LOOP, method="20x20x10 box with its top loop rounded r1: 4000 - 220/3 + 18*pi",
         tol_rel=1e-3),
    case("corners-l-concave", L6, "Round the inside corner of an L block", "fillet",
         {"base": "l_block", "edges": [{"roles": None, "midpoint": [10, 5, 5]}],
          "radius": 1.0, "mode": "constant"},
         L_CONCAVE, method="L block volume 2500 plus 20*(1-pi/4)", tol_rel=1e-4),
    case("corners-unequal-mitres", L6, "Round a top loop at 1 mm and sides at 2 mm", "fillet",
         {"base": {"type": "box", "size": [20, 20, 10]},
          "steps": [{"edges": [{"midpoint": m} for m in
                               ([10, 0, 10], [10, 20, 10], [0, 10, 10], [20, 10, 10])],
                     "radius": 1.0},
                    {"edges": [{"midpoint": m} for m in
                               ([0, 0, 5], [20, 0, 5], [20, 20, 5], [0, 20, 5])],
                     "radius": 2.0}],
          "edges": "steps"},
         3950.54249556093264192891406600233053869536782548,
         method="parts/fillets/cases.jsonl unequal-mitres reference volume", tol_rel=1e-3),
    case("corners-narrow-mitres", L6, "Round a top loop at 1 mm and sides at 0.5 mm", "fillet",
         {"base": {"type": "box", "size": [20, 20, 10]},
          "steps": [{"edges": [{"midpoint": m} for m in
                               ([10, 0, 10], [10, 20, 10], [0, 10, 10], [20, 10, 10])],
                     "radius": 1.0},
                    {"edges": [{"midpoint": m} for m in
                               ([0, 0, 5], [20, 0, 5], [20, 20, 5], [0, 20, 5])],
                     "radius": 0.5}],
          "edges": "steps"},
         3981.14478206068032165465886714390960314813664,
         method="parts/fillets/cases.jsonl narrow-mitres reference volume", tol_rel=1e-3),
]

# L7: hollow and thicken.
CASES += [
    case("shell-box-top", L7, "Hollow a box through its top, wall 1 mm", "shell",
         {"base": {"type": "box", "size": [40, 30, 20]}, "open": ["top"], "thickness": 1.0},
         24000.0 - 38 * 28 * 19, method="40x30x20 box less 38x28x19 cavity", tol_rel=1e-3),
    case("shell-box-side", L7, "Hollow a box through one side, wall 1 mm", "shell",
         {"base": {"type": "box", "size": [40, 30, 20]}, "open": ["x_max"], "thickness": 1.0},
         24000.0 - 39 * 28 * 18, method="40x30x20 box less 39x28x18 cavity", tol_rel=1e-3),
    case("shell-cylinder-top", L7, "Hollow a cylinder through its top, wall 1 mm", "shell",
         {"base": {"type": "cylinder", "radius": 5, "height": 10}, "open": ["top"], "thickness": 1.0},
         250.0 * PI - 144.0 * PI, method="cylinder r5 h10 less r4 x 9 cavity", tol_rel=1e-3),
    case("thicken-plate", L7, "Thicken a 20 x 15 mm face by 3 mm", "thicken",
         {"width": 20, "height": 15, "thickness": 3},
         900.0, method="20 x 15 x 3 mm", tol_rel=1e-3),
    case("thicken-plate-2", L7, "Thicken a 30 x 10 mm face by 1.5 mm", "thicken",
         {"width": 30, "height": 10, "thickness": 1.5},
         450.0, method="30 x 10 x 1.5 mm", tol_rel=1e-3),
]

# L8: drafted (tapered) extrusions.
def _rect_taper(w, d, h, deg):
    off = h * math.tan(math.radians(deg))
    w2 = w - 2 * off
    d2 = d - 2 * off
    return h * (w * d + (w * (d2 - d) + d * (w2 - w)) / 2.0
                + (w2 - w) * (d2 - d) / 3.0)


CASES += [
    case("draft-rect-5-in", L8, "Draft a 20 x 10 mm profile inward 5 degrees", "taper",
         {"profile": "rect", "size": [20, 10], "height": 10, "angle": 5, "outward": False},
         _rect_taper(20, 10, 10, 5), method="frustum of 20x10 to contracted top", tol_rel=1e-3),
    case("draft-rect-10-in", L8, "Draft a 20 x 10 mm profile inward 10 degrees", "taper",
         {"profile": "rect", "size": [20, 10], "height": 10, "angle": 10, "outward": False},
         _rect_taper(20, 10, 10, 10), method="frustum of 20x10 to contracted top", tol_rel=1e-3),
    case("draft-rect-5-out", L8, "Draft a 20 x 10 mm profile outward 5 degrees", "taper",
         {"profile": "rect", "size": [20, 10], "height": 10, "angle": 5, "outward": True},
         _rect_taper(20, 10, 10, -5), method="frustum of 20x10 to expanded top", tol_rel=1e-3),
    case("draft-circle-5-in", L8, "Draft a r5 circle inward 5 degrees", "taper",
         {"profile": "circle", "radius": 5, "height": 10, "angle": 5, "outward": False},
         PI * 10 / 3.0 * (25 + 5 * (5 - 10 * math.tan(math.radians(5))) +
                          (5 - 10 * math.tan(math.radians(5))) ** 2),
         method="cone frustum from r5 inward 5 degrees", tol_rel=1e-3),
    case("draft-circle-10-in", L8, "Draft a r5 circle inward 10 degrees", "taper",
         {"profile": "circle", "radius": 5, "height": 10, "angle": 10, "outward": False},
         PI * 10 / 3.0 * (25 + 5 * (5 - 10 * math.tan(math.radians(10))) +
                          (5 - 10 * math.tan(math.radians(10))) ** 2),
         method="cone frustum from r5 inward 10 degrees", tol_rel=1e-3),
]

# L9: bend and twist (Catallax's deformation). Outside checks use the exact
# volume scaling/formula and independent bounding box sampling.
CASES += [
    case("twist-bar-45", L9, "Twist a 10 x 10 x 100 bar 45 degrees", "twist",
         {"angle": 45, "length": 100},
         10000.0, method="twist preserves volume; bounding box sampled from the map",
         tol_rel=1e-3, tol_abs=0.0),
    case("twist-bar-90", L9, "Twist a 10 x 10 x 100 bar 90 degrees", "twist",
         {"angle": 90, "length": 100},
         10000.0, method="twist preserves volume; bounding box sampled from the map",
         tol_rel=1e-3, tol_abs=0.0),
    case("bend-plate-20", L9, "Bend a plate about its neutral plane, R20", "bend",
         {"radius": 20, "toward": [0, 1, 0]},
         1200.0, method="plate 30x2x20 centred on the neutral plane keeps volume",
         tol_rel=1e-3, tol_abs=0.0),
    case("bend-plate-40", L9, "Bend a plate off its neutral plane, R40", "bend",
         {"radius": 40, "toward": [0, 1, 0]},
         600.0, method="volume scales by u/R; plate y 19..21 scales to 20/40",
         tol_rel=1e-3, tol_abs=0.0),
]
# Keep the bounding boxes attached to the deformation cases for the checker.
CASES[-4]["params"]["bbox"] = twist_bbox(45)
CASES[-3]["params"]["bbox"] = twist_bbox(90)
CASES[-2]["params"]["bbox"] = bend_bbox(20)
CASES[-1]["params"]["bbox"] = bend_bbox(40)

# L10: lofts, sweeps, springs and a helical thread-like rib.
_SPRING_R = 17.0
_SPRING_TURNS = 2
_SPRING_PITCH = 3.0
_SPRING_LEN = _SPRING_TURNS * math.hypot(2 * PI * _SPRING_R, _SPRING_PITCH)
_SPRING_VOL = PI * 1.0 ** 2 * _SPRING_LEN
CASES += [
    case("loft-circles", L10, "Loft two circles from r5 to r3 over 10 mm", "loft",
         {"sections": [{"type": "circle", "radius": 5, "z": 0},
                       {"type": "circle", "radius": 3, "z": 10}]},
         PI * 10 / 3.0 * (25 + 15 + 9), method="cone frustum r5 to r3 h10", tol_rel=1e-3),
    case("loft-rects", L10, "Loft a 20 square to a 10 square over 10 mm", "loft",
         {"sections": [{"type": "rect", "size": [20, 20], "z": 0},
                       {"type": "rect", "size": [10, 10], "z": 10}]},
         10 / 3.0 * (400 + 100 + 200), method="prismatoid 20^2 to 10^2 over 10", tol_rel=1e-3),
    case("sweep-line", L10, "Sweep a 4 x 2 rectangle 10 mm along a line", "sweep_line",
         {"size": [4, 2], "length": 10},
         80.0, method="profile area 8 times path length 10", tol_rel=1e-3),
    case("sweep-arc", L10, "Sweep a 2 x 2 bar along a quarter arc R10", "sweep_arc",
         {"width": 2.0, "height": 2.0, "arc_radius": 10.0, "angle_deg": 90.0},
         2.0 * 2.0 * (10.0 * PI / 2.0),
         method="rectangular section area 4 times arc length R*pi/2", tol_rel=1e-2),
    case("spring-helix", L10, "Sweep a r1 wire along a 2-turn helix R17 pitch 3", "spring",
         {"radius": 17.0, "wire_radius": 1.0, "turns": 2, "pitch": 3.0},
         _SPRING_VOL, method="wire area pi r^2 times helix length 2*hypot(2*pi*R,pitch)",
         tol_rel=1e-2),
    case("thread-rib", L10, "Sweep a 2 x 3 rib along a 2-turn helix R10 pitch 5", "helix_rib",
         {"radius": 10.0, "width": 2.0, "height": 3.0, "turns": 2, "pitch": 5.0},
         2 * PI * 2 * (2.0 * 3.0) * (10.0 + 2.0 / 2.0),
         method="Pappus for a screw sweep: 2*pi*N*A*r_centroid", tol_rel=1e-2),
]

# L11: freeform spline and ellipse profiles.
CASES += [
    case("freeform-bezier-arch", L11, "Extrude a cubic Bezier arch 10 mm", "freeform_extrude",
         {"profile": "bezier_arch", "variant": 1, "height": 10},
         1200.0, method="Bezier arch area 120 x 10 mm", tol_rel=1e-3),
    case("freeform-bezier-arch-tall", L11, "Extrude a taller cubic Bezier arch 8 mm", "freeform_extrude",
         {"profile": "bezier_arch", "variant": 2, "height": 8},
         1440.0, method="Bezier arch area 180 x 8 mm", tol_rel=1e-3),
    case("freeform-quadratic-bezier", L11, "Extrude a quadratic Bezier arch 8 mm", "freeform_extrude",
         {"profile": "bezier_arch", "variant": 3, "height": 8},
         640.0, method="quadratic Bezier arch area 80 x 8 mm", tol_rel=1e-3),
    case("freeform-ellipse-loft", L11, "Loft an ellipse from 20x10 to 10x5 over 10 mm", "freeform_ellipse_loft",
         {"sections": [{"semi_a": 10, "semi_b": 5, "z": 0}, {"semi_a": 5, "semi_b": 2.5, "z": 10}]},
         10 / 3.0 * (50 * PI + 12.5 * PI + 25 * PI),
         method="homothetic ellipse sections: pi*(10*5 + 5*2.5 + sqrt(1250)) * 10/3",
         tol_rel=1e-3),
    case("freeform-bezier-loft", L11, "Loft a Bezier arch from 20 mm to a half-scale copy", "freeform_bezier_loft",
         {"profile": "bezier_arch", "scale": 0.5, "height": 10},
         10 / 3.0 * (120.0 + 30.0 + 60.0),
         method="homothetic Bezier arch sections: h/3*(A1+A2+sqrt(A1*A2))", tol_rel=1e-3),
]

# L12: sections and hidden-line drawings.
ISO = math.sqrt(2.0 / 3.0)
CASES += [
    case("section-box", L12, "Section a box with a plane", "section",
         {"base": {"type": "box", "size": [20, 10, 6]},
          "planes": [{"origin": [0, 0, 3], "normal": [0, 0, 1]}],
          "expected_length": 60.0},
         60.0, method="20 x 10 rectangle perimeter", tol_rel=1e-3),
    case("section-cylinder-axis", L12, "Section a cylinder along its axis", "section",
         {"base": {"type": "cylinder", "radius": 5, "height": 10},
          "planes": [{"origin": [0, 0, 0], "normal": [1, 0, 0]}],
          "expected_length": 40.0},
         40.0, method="10 x 10 axial rectangle perimeter", tol_rel=1e-3),
    case("section-cylinder-cross", L12, "Section a cylinder across its axis", "section",
         {"base": {"type": "cylinder", "radius": 5, "height": 10},
          "planes": [{"origin": [0, 0, 5], "normal": [0, 0, 1]}],
          "expected_length": 10 * PI},
         10 * PI, method="circle r5 circumference", tol_rel=1e-3),
    case("drawing-box-iso", L12, "Draw a 20 x 10 x 6 box in isometric with hidden lines", "drawing",
         {"base": {"type": "box", "size": [20, 10, 6]},
          "direction": [1, 1, 1],
          "expected_visible": 3 * (20 + 10 + 6) * ISO,
          "expected_hidden": (20 + 10 + 6) * ISO},
         3 * (20 + 10 + 6) * ISO, method="visible outline matches the filled mesh outline within 2 px on an 800 px sheet, with no gap; hidden lines present",
         tol_rel=1e-3),
    case("drawing-box2-iso", L12, "Draw a 30 x 20 x 10 box in isometric with hidden lines", "drawing",
         {"base": {"type": "box", "size": [30, 20, 10]},
          "direction": [1, 1, 1],
          "expected_visible": 3 * (30 + 20 + 10) * ISO,
          "expected_hidden": (30 + 20 + 10) * ISO},
         3 * (30 + 20 + 10) * ISO, method="visible outline matches the filled mesh outline within 2 px on an 800 px sheet, with no gap; hidden lines present",
         tol_rel=1e-3),
]

# L13: weight with a stated error.
weight_solids = [
    ("weight-box", "Weigh a box with a stated error", {"type": "box", "size": [20, 10, 5]}, 1000.0, "box 20x10x5"),
    ("weight-cylinder", "Weigh a cylinder with a stated error", {"type": "cylinder", "radius": 5, "height": 10}, 250 * PI, "cylinder r5 h10"),
    ("weight-sphere", "Weigh a sphere with a stated error", {"type": "sphere", "radius": 4}, 256 * PI / 3, "sphere r4"),
    ("weight-cone", "Weigh a cone with a stated error", {"type": "cone", "r1": 6, "r2": 2, "height": 9}, 156 * PI, "cone frustum r6 r2 h9"),
    ("weight-torus", "Weigh a torus with a stated error", {"type": "torus", "major": 6, "minor": 2}, 48 * PI * PI, "torus R6 r2"),
]
for id, title, spec, vol, method in weight_solids:
    CASES.append(case(id, L13, title, "weight", {"solid": spec}, vol, method=method, tol_rel=1e-6))


# ------------------------------------------------- new fixed cases (before run)
# 20 public STEP picks per listed operation, fixed by select_public.py before
# any kernel is run.  Truths are formula differences or reference values
# computed from the input geometry, never from a kernel result.
_PICKS = json.loads((Path(__file__).with_name("public-picks.json")).read_text())["groups"]

_PUBLIC_LINE = {
    "open": L1,
    "save": L2,
    "move_face": L3,
    "drill": L4,
    "slot": L4,
    "mirror_unite": L4,
    "round_edge": L5,
    "round_rim": L5,
    "hollow": L7,
    "section": L12,
    "drawing": L12,
}
_PUBLIC_TITLE = {
    "open": "Open a public STEP part {id}",
    "save": "Save a public STEP part {id} and reopen it in another program",
    "move_face": "Move a flat face of public part {id} out by 1 mm",
    "drill": "Drill a 4 mm through hole in public part {id}",
    "slot": "Cut a 10 x 4 mm slot through public part {id}",
    "mirror_unite": "Mirror public part {id} about a flat face and unite",
    "round_edge": "Round one straight edge of public part {id} at r1",
    "round_rim": "Round a circular rim of public part {id} at r1",
    "hollow": "Hollow public part {id} inward 1 mm through a flat face",
    "section": "Section public part {id} at its mid plane",
    "drawing": "Draw public part {id} in isometric with hidden lines",
}
_PUBLIC_METHOD = {
    "open": "OpenCASCADE reference volume of the public input; exported STEP read by an outside reader",
    "save": "input volume; saved STEP reopened by a second program",
    "move_face": "base volume + planar face area x 1 mm",
    "drill": "base volume - pi x 2^2 x through thickness",
    "slot": "base volume - 10 x 4 x through thickness",
    "mirror_unite": "2 x base volume; mirror plane is a flat face of the part (one solid or two touching bodies)",
    "round_edge": "base volume - removed fillet volume along the edge's tangent chain (straight edge formula 1^2 x (1 - pi/4), with curvature correction on convex arcs)",
    "round_rim": "base volume - 2 x pi x ((R - 1) x 1^2 x (1 - pi/4) + 1/6)",
    "hollow": "valid single solid; volume reduced; outer bounds unchanged; second program reads STEP",
    "section": "OpenCASCADE section perimeter of the public input at the fixed plane, measured before the run",
    "drawing": "visible outline matches the filled mesh outline within 2 px on an 800 px sheet, with no gap; hidden lines present",
}
for _op, _items in _PICKS.items():
    _line = _PUBLIC_LINE[_op]
    for _item in _items:
        _mid = _item["model_id"]
        if _item.get("expect") == "refuse":
            _expected = None
            _tol = 0.0
        elif _op == "hollow":
            _expected = _item["base_volume"]
            _tol = 0.0
        elif _op == "section":
            _expected = _item["expected_length"]
            _tol = 0.02
        elif _op == "drawing":
            _expected = 0.0
            _tol = 0.0
        elif _op in ("open", "save"):
            _expected = _item["base_volume"]
            _tol = 1e-4
        else:
            _expected = _item["expected"]
            _tol = 1e-3
        CASES.append(case(
            "pub-" + _op.replace("_", "-") + "-" + _mid,
            _line, _PUBLIC_TITLE[_op].format(id=_mid), "public_op",
            dict(_item), _expected, method=_item.get("method", _PUBLIC_METHOD[_op]), tol_rel=_tol))

# Harder own shapes.  The volumes without a closed form are checked by valid
# STEP, a second program and a fixed volume interval; the interval is part of
# the case definition before any run.
_HARD_SPRING_PLATE = (
    60.0 * 60.0 * 4.0 - PI * 11.0 ** 2 * 4.0
    + PI * 1.5 ** 2 * (4.0 * math.hypot(2 * PI * 8.0, 4.0))
)
CASES += [
    case("hard-corner-three-radii", L6,
         "Round three edges meeting at one corner with radii 1, 2 and 3 mm",
         "hard_corner_three_radii",
         {"base_volume": 8000.0, "vol_min": 6000.0, "vol_max": 8000.0,
          "radii": [1.0, 2.0, 3.0]},
         8000.0,
         method="valid single solid, volume in [6000, 8000) mm3; second program reads STEP",
         tol_rel=0.0),
    case("hard-hollow-rounded", L7,
         "Hollow a 40 x 30 x 20 block with its vertical edges rounded r2",
         "hard_hollow_rounded",
         {"base_volume": 24000.0, "vol_min": 1000.0, "vol_max": 20000.0,
          "bbox": [0.0, 0.0, 0.0, 40.0, 30.0, 20.0]},
         24000.0,
         method="valid single solid inside the original bounds, four vertical edges rounded r2 then shell 1.5 mm through the top, volume in [1000, 20000); second program reads STEP",
         tol_rel=0.0),
    case("hard-draft-after-round", L8,
         "Draft a side face 5 degrees after rounding its top edge r2",
         "hard_draft_after_round",
         {"base_volume": 6000.0, "vol_min": 3000.0, "vol_max": 6000.0},
         6000.0,
         method="valid single solid, volume in [3000, 6000) mm3 after r2 edge round then 5 degree draft; second program reads STEP",
         tol_rel=0.0),
    case("hard-freeform-hole-round", L11,
         "Bezier arch body with a 4 mm through hole and one rounded edge",
         "hard_freeform_hole_round",
         {"base_volume": 1200.0, "vol_min": 800.0,
          "vol_max": 1200.0 - PI * 2.0 ** 2 * 10.0},
         1200.0 - PI * 2.0 ** 2 * 10.0,
         method="valid single solid; volume below Bezier arch 1200 less a 4 mm through hole and one r1 edge; second program reads STEP",
         tol_rel=0.0),
    case("hard-spring-plate", L10,
         "A helical spring passes through a hole in a plate",
         "hard_spring_plate",
         {"allow_solids": [1, 2]}, _HARD_SPRING_PLATE,
         method="plate 60 x 60 x 4 less r11 hole plus spring R8 wire r1.5, 4 turns pitch 4: 60*60*4 - pi*11^2*4 + pi*1.5^2*4*hypot(2*pi*8,4)",
         tol_rel=0.02),
]

# ------------------------------------------------------------ timing jobs
TIMING_JOBS = [
    {"id": "job-drill", "title": "Drill a hole", "kind": "hole",
     "params": {"base": {"type": "box", "size": [30, 30, 5]},
                "holes": [{"position": [15, 15, 5], "diameter": 8, "depth": "through", "direction": [0, 0, -1]}]}},
    {"id": "job-cut", "title": "Cut a cylinder", "kind": "boolean_cut",
     "params": {"base": {"type": "box", "size": [40, 30, 20]},
                "tool": {"type": "cylinder", "radius": 5, "height": 24, "base": [20, 15, -2]}}},
    {"id": "job-round", "title": "Round an edge", "kind": "fillet",
     "params": {"base": {"type": "box", "size": [20, 20, 10]},
                "edges": [{"roles": [{"role": "end"}, {"role": {"side": {"segment": "y_min"}}}],
                           "midpoint": [10, 0, 10]}], "radius": 1.0, "mode": "constant"}},
    {"id": "job-hollow", "title": "Hollow a box", "kind": "shell",
     "params": {"base": {"type": "box", "size": [40, 30, 20]}, "open": ["top"], "thickness": 1.0}},
    {"id": "job-save-step", "title": "Save STEP", "kind": "save",
     "params": {"solid": {"type": "box", "size": [50, 30, 20]}, "format": "step"}},
    {"id": "job-save-iges", "title": "Save IGES", "kind": "save",
     "params": {"solid": {"type": "box", "size": [50, 30, 20]}, "format": "iges"}},
    {"id": "job-plate-holes", "title": "Plate with four holes", "kind": "hole",
     "params": {"base": {"type": "box", "size": [60, 40, 8]},
                "holes": [{"position": [10, 10, 8], "diameter": 6, "depth": "through", "direction": [0, 0, -1]},
                          {"position": [50, 10, 8], "diameter": 6, "depth": "through", "direction": [0, 0, -1]},
                          {"position": [10, 30, 8], "diameter": 6, "depth": "through", "direction": [0, 0, -1]},
                          {"position": [50, 30, 8], "diameter": 6, "depth": "through", "direction": [0, 0, -1]}]}},
    {"id": "job-draft", "title": "Draft an extrusion", "kind": "taper",
     "params": {"profile": "rect", "size": [20, 10], "height": 10, "angle": 5, "outward": False}},
    {"id": "job-loft", "title": "Loft two circles", "kind": "loft",
     "params": {"sections": [{"type": "circle", "radius": 5, "z": 0},
                             {"type": "circle", "radius": 3, "z": 10}]}},
    {"id": "job-edit20", "title": "Change one dimension early in a 20-step part", "kind": "edit20",
     "params": {"width": 60.0, "edited_width": 64.0}},
]

# The 20-step part: one sketch and extrude, then 18 through holes in a 6 x 3
# grid inside the original 60 mm plate. Changing the plate width adds a strip
# with no holes, so its volume changes by delta_w * 40 * 10.
EDIT20_HOLES = [(5 + 10 * i, 10 + 10 * j) for i in range(6) for j in range(3)]

CASES_BY_ID = {c["id"]: c for c in CASES}
