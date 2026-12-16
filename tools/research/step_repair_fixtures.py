#!/usr/bin/env python3
"""Write the small STEP fixtures for the P4 import repairs.

Usage: step_repair_fixtures.py OUTPUT_DIR

Each fixture is one exporter defect on an otherwise valid part, with a control
part where it helps. Decimals are exact terminating decimals of the rationals
used here. crates/catallax-import/tests/fixtures/repairs holds the
fixtures the tests open; docs/research/step-import-repairs/README.md records
what main and the repairs make of every fixture this script writes.
"""

import sys, os
from fractions import Fraction as F
out = sys.argv[1]
os.makedirs(out, exist_ok=True)

def num(x):
    x = F(x)
    if x.denominator == 1: return f"{x.numerator}."
    # terminating decimal
    d = x.denominator; k = 0
    while d % 2 == 0: d//=2
    while d % 5 == 0: d//=5
    assert d == 1, x
    s = f"{float(x):.12f}".rstrip('0')
    assert F(s) == x, (s, x)
    return s

class W:
    def __init__(s): s.lines=[]; s.pts={}; s.verts={}
    def add(s, t): s.lines.append(t); return len(s.lines)
    def pt(s, p): return s.add("CARTESIAN_POINT('',(%s))" % ",".join(num(c) for c in p))
    def dir(s, d): return s.add("DIRECTION('',(%s))" % ",".join(num(c) for c in d))
    def vert(s, p):
        p = tuple(F(c) for c in p)
        if p not in s.verts: s.verts[p] = s.add("VERTEX_POINT('',#%d)" % s.pt(p))
        return s.verts[p]
    def line_edge(s, a, b):
        a = tuple(F(c) for c in a); b = tuple(F(c) for c in b)
        d = tuple(y-x for x,y in zip(a,b))
        L2 = sum(c*c for c in d)
        # direction: unnormalised rational direction is fine in STEP; magnitude = length if rational
        vec = s.add("VECTOR('',#%d,1.)" % s.dir(d))
        ln = s.add("LINE('',#%d,#%d)" % (s.pt(a), vec))
        return s.add("EDGE_CURVE('',#%d,#%d,#%d,.T.)" % (s.vert(a), s.vert(b), ln))
    def curve_edge(s, a, b, curve):
        return s.add("EDGE_CURVE('',#%d,#%d,#%d,.T.)" % (s.vert(a), s.vert(b), curve))
    def bspline_curve(s, deg, ctrl, mults, knots):
        ps = ",".join("#%d" % s.pt(p) for p in ctrl)
        return s.add("B_SPLINE_CURVE_WITH_KNOTS('',%d,(%s),.UNSPECIFIED.,.F.,.F.,(%s),(%s),.UNSPECIFIED.)" % (
            deg, ps, ",".join(str(m) for m in mults), ",".join(num(k) for k in knots)))
    def plane(s, origin, normal, xdir):
        ax = s.add("AXIS2_PLACEMENT_3D('',#%d,#%d,#%d)" % (s.pt(origin), s.dir(normal), s.dir(xdir)))
        return s.add("PLANE('',#%d)" % ax)
    def bspline_surface(s, du, dv, grid, um, uk, vm, vk, uclosed=False):
        rows = ",".join("(" + ",".join("#%d" % s.pt(p) for p in row) + ")" for row in grid)
        return s.add("B_SPLINE_SURFACE_WITH_KNOTS('',%d,%d,(%s),.UNSPECIFIED.,%s,.F.,.F.,(%s),(%s),(%s),(%s),.UNSPECIFIED.)" % (
            du, dv, rows, ".T." if uclosed else ".F.", ",".join(map(str,um)), ",".join(map(str,vm)),
            ",".join(num(k) for k in uk), ",".join(num(k) for k in vk)))
    def face(s, name, surface, loops, same=True):
        bounds = []
        for i,(lp, ori) in enumerate(loops):
            oes = ",".join("#%d" % s.add("ORIENTED_EDGE('',*,*,#%d,.%s.)" % (e, "T" if f else "F")) for e,f in lp)
            el = s.add("EDGE_LOOP('',(%s))" % oes)
            bounds.append(s.add("%s('',#%d,.%s.)" % ("FACE_OUTER_BOUND" if i==0 else "FACE_BOUND", el, "T" if ori else "F")))
        return s.add("ADVANCED_FACE('%s',(%s),#%d,.%s.)" % (name, ",".join("#%d"%b for b in bounds), surface, "T" if same else "F"))
    def solid(s, faces):
        sh = s.add("CLOSED_SHELL('',(%s))" % ",".join("#%d"%f for f in faces))
        return s.add("MANIFOLD_SOLID_BREP('part',#%d)" % sh)
    def text(s, roots):
        n = len(s.lines)
        body = "".join("#%d=%s;\n" % (i+1, l) for i,l in enumerate(s.lines))
        ctx = n+1; unit = n+2; rep = n+3
        body += "#%d=( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#%d,#%d)) REPRESENTATION_CONTEXT('',''));\n" % (ctx, unit, n+4)
        body += "#%d=( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );\n" % unit
        body += "#%d=ADVANCED_BREP_SHAPE_REPRESENTATION('',(%s),#%d);\n" % (rep, ",".join("#%d"%r for r in roots), ctx)
        body += "#%d=( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.) );\n" % (n+4)
        m = n+4
        body += "#%d=APPLICATION_CONTEXT('');\n" % (m+1)
        body += "#%d=PRODUCT_CONTEXT('',#%d,'mechanical');\n" % (m+2, m+1)
        body += "#%d=PRODUCT('part','part','',(#%d));\n" % (m+3, m+2)
        body += "#%d=PRODUCT_DEFINITION_FORMATION('','',#%d);\n" % (m+4, m+3)
        body += "#%d=PRODUCT_DEFINITION_CONTEXT('part definition',#%d,'design');\n" % (m+5, m+1)
        body += "#%d=PRODUCT_DEFINITION('design','',#%d,#%d);\n" % (m+6, m+4, m+5)
        body += "#%d=PRODUCT_DEFINITION_SHAPE('','',#%d);\n" % (m+7, m+6)
        body += "#%d=SHAPE_DEFINITION_REPRESENTATION(#%d,#%d);\n" % (m+8, m+7, rep)
        return ("ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('synthetic'),'2;1');\nFILE_NAME('f.step','',(''),(''),'','','');\n"
                "FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n" + body + "ENDSEC;\nEND-ISO-10303-21;\n")

def poly_face(w, name, pts, normal, xdir, loops=None, same=True, flip_loop=False):
    """Planar face; pts outer polygon counter-clockwise about normal (the face normal)."""
    loops = loops or [pts]
    edges = []
    for li, poly in enumerate(loops):
        lp = []
        for i in range(len(poly)):
            a, b = poly[i], poly[(i+1)%len(poly)]
            lp.append(w.edge(a, b))
        if flip_loop:
            lp = [(e, not f) for e, f in reversed(lp)]
        edges.append((lp, True))
    return w.face(name, w.plane(pts[0], normal, xdir), edges, same)

def edge_registry(w):
    reg = {}
    def edge(a, b):
        a = tuple(F(c) for c in a); b = tuple(F(c) for c in b)
        if (b, a) in reg: return (reg[(b, a)], False)
        if (a, b) in reg: return (reg[(a, b)], True)
        reg[(a, b)] = w.line_edge(a, b)
        return (reg[(a, b)], True)
    w.edge = edge

def box_faces(X, Y, Z):
    """Six faces of [0,X]x[0,Y]x[0,Z], loops ccw about outward normal."""
    P = lambda x,y,z: (x,y,z)
    faces = {}
    faces['bottom'] = ([P(0,0,0),P(0,Y,0),P(X,Y,0),P(X,0,0)], (0,0,-1), (1,0,0))
    faces['top'] = ([P(0,0,Z),P(X,0,Z),P(X,Y,Z),P(0,Y,Z)], (0,0,1), (1,0,0))
    faces['front'] = ([P(0,0,0),P(X,0,0),P(X,0,Z),P(0,0,Z)], (0,-1,0), (1,0,0))
    faces['back'] = ([P(0,Y,0),P(0,Y,Z),P(X,Y,Z),P(X,Y,0)], (0,1,0), (1,0,0))
    faces['left'] = ([P(0,0,0),P(0,0,Z),P(0,Y,Z),P(0,Y,0)], (-1,0,0), (0,1,0))
    faces['right'] = ([P(X,0,0),P(X,Y,0),P(X,Y,Z),P(X,0,Z)], (1,0,0), (0,1,0))
    return faces

def write(name, w, roots):
    open(os.path.join(out, name), "w").write(w.text(roots))

# 0. control: a clean box
w = W(); edge_registry(w)
fs = [poly_face(w, k, *v) for k, v in box_faces(10, 20, 30).items()]
write("control-box.step", w, [w.solid(fs)])

# An extra sheet shares a bottom edge with two box faces.
w = W(); edge_registry(w)
fs = [poly_face(w, k, *v) for k, v in box_faces(10, 20, 30).items()]
fs.append(poly_face(w, 'flange', [(0,0,0),(0,-5,0),(10,-5,0),(10,0,0)], (0,0,1), (1,0,0)))
write("box-with-flange.step", w, [w.solid(fs)])

# 1. orientation: one face written inside out (normal in, loop reversed): self-consistent face,
#    but its edge uses run the same way as its neighbours'.
w = W(); edge_registry(w)
fs = []
for k, (pts, n, x) in box_faces(10, 20, 30).items():
    if k == 'right':
        fs.append(poly_face(w, k, pts, n, x, same=False, flip_loop=True))
    else:
        fs.append(poly_face(w, k, pts, n, x))
write("box-one-face-inside-out.step", w, [w.solid(fs)])

# 2. touching loops: a tetrahedral pocket whose rim touches the top face's outer edge at one vertex.
w = W(); edge_registry(w)
X, Y, Z = 10, 10, 10
A, B, C, D = (5,0,Z), (3,4,Z), (7,4,Z), (5,4,6)
faces = box_faces(X, Y, Z)
fs = []
for k, (pts, n, x) in faces.items():
    if k == 'top':
        outer = [(0,0,Z), A, (X,0,Z), (X,Y,Z), (0,Y,Z)]
        hole = [A, B, C]   # clockwise about +z: A(5,0) -> B(3,4) -> C(7,4)
        fs.append(poly_face(w, 'top', outer, n, x, loops=[outer, hole]))
    elif k == 'front':
        fs.append(poly_face(w, 'front', [(0,0,0),(X,0,0),(X,0,Z),A,(0,0,Z)], n, x))
    else:
        fs.append(poly_face(w, k, pts, n, x))
# pocket walls, loops ccw about the normal pointing into the pocket (out of the material)
def tri_normal(a,b,c):
    u=[F(b[i])-F(a[i]) for i in range(3)]; v=[F(c[i])-F(a[i]) for i in range(3)]
    return (u[1]*v[2]-u[2]*v[1], u[2]*v[0]-u[0]*v[2], u[0]*v[1]-u[1]*v[0])
for name, tri in [('pocket-ab', [A, D, B]), ('pocket-bc', [B, D, C]), ('pocket-ca', [C, D, A])]:
    n = tri_normal(*tri)
    x = tuple(F(tri[1][i])-F(tri[0][i]) for i in range(3))
    fs.append(poly_face(w, name, tri, n, x))
write("pocket-touching-top-rim.step", w, [w.solid(fs)])


# 3. patch short of its trims: top face is a quadratic patch over y in [1/64, 63/64] of the
#    parabolic roof z = 10 + 8t(1-t), y = 10t; its edges and vertices sit on the full roof.
X, Y, Z = 10, 10, 10
P0, P1, P2 = (F(0), F(10)), (F(5), F(14)), (F(10), F(10))
def bez(t):
    return tuple(P0[i]*(1-t)**2 + P1[i]*2*t*(1-t) + P2[i]*t*t for i in range(2))
def blossom(a, b):
    return tuple(P0[i]*(1-a)*(1-b) + P1[i]*((1-a)*b + a*(1-b)) + P2[i]*a*b for i in range(2))
def roof(fname, a, b):
  global w
  w = W(); edge_registry(w)
  Q = [bez(a), blossom(a, b), bez(b)]
  grid = [[(x, q[0], q[1]) for q in Q] for x in (0, X)]   # u along x (degree 1), v along y (degree 2)
  roof = w.bspline_surface(1, 2, grid, [2,2], [0,1], [3,3], [0,1])
  def roof_curve(x):
      return w.bspline_curve(2, [(x, p[0], p[1]) for p in (P0, P1, P2)], [3,3], [0,1])
  left_c, right_c = roof_curve(0), roof_curve(X)
  e_left = w.curve_edge((0,0,Z), (0,Y,Z), left_c)
  e_right = w.curve_edge((X,0,Z), (X,Y,Z), right_c)
  fs = []
  faces = box_faces(X, Y, Z)
  for k in ['bottom', 'front', 'back']:
      pts, n, x = faces[k]; fs.append(poly_face(w, k, pts, n, x))
  # left (x=0, normal -x): (0,0,0) -> (0,0,Z) -> roof -> (0,Y,Z) -> (0,Y,0)
  e = w.edge
  fs.append(w.face('left', w.plane((0,0,0),(-1,0,0),(0,1,0)),
      [([e((0,0,0),(0,0,Z)), (e_left, True), e((0,Y,Z),(0,Y,0)), e((0,Y,0),(0,0,0))], True)]))
  # right (x=X, normal +x): (X,0,0) -> (X,Y,0) -> (X,Y,Z) -> roof back -> (X,0,Z)
  fs.append(w.face('right', w.plane((X,0,0),(1,0,0),(0,1,0)),
      [([e((X,0,0),(X,Y,0)), e((X,Y,0),(X,Y,Z)), (e_right, False), e((X,0,Z),(X,0,0))], True)]))
  # roof, normal along du x dv = (1,0,0) x (0,1,dz) points up-ish: ccw about it: (0,0,Z)->(X,0,Z)->(X,Y,Z)->(0,Y,Z)
  fs.append(w.face('roof', roof,
      [([e((0,0,Z),(X,0,Z)), (e_right, True), e((X,Y,Z),(0,Y,Z)), (e_left, False)], True)]))
  write(fname, w, [w.solid(fs)])

roof("control-roof.step", F(0), F(1))
roof("roof-patch-short-of-its-trims.step", F(1,64), F(63,64))

# 4. closed patch whose seam runs inside a face: a rounded-square tube from z=0 to z=H.
#    The lateral surface closes in u; its rims are four parabolic spans with vertices at
#    (5,0), (0,5), (-5,0), (0,-5); vertical edges at (5,0), (0,5), (-5,0) split it into three faces.
def tube(name, start):
    w = W(); edge_registry(w)
    H = 10
    ring = [(5,0),(5,5),(0,5),(-5,5),(-5,0),(-5,-5),(0,-5),(5,-5)]   # knot points at even indices
    k = ring.index(start)
    loop = ring[k:] + ring[:k] + [ring[k]]
    grid = [[(p[0], p[1], 0), (p[0], p[1], H)] for p in loop]
    tube_s = w.bspline_surface(2, 1, grid, [3,2,2,2,3], [0,1,2,3,4], [2,2], [0,1], uclosed=True)
    knots = [ring[i] for i in (0,2,4,6)]          # (5,0),(0,5),(-5,0),(0,-5)
    rim = {}
    for z in (0, H):
        for i in range(4):
            a, c, b = ring[2*i], ring[2*i+1], ring[(2*i+2)%8]
            cv = w.bspline_curve(2, [(a[0],a[1],z),(c[0],c[1],z),(b[0],b[1],z)], [3,3], [0,1])
            rim[(i, z)] = w.curve_edge((a[0],a[1],z), (b[0],b[1],z), cv)
    e = w.edge
    fs = []
    fs.append(w.face('bottom', w.plane((0,0,0),(0,0,-1),(1,0,0)),
        [([(rim[(i,0)], False) for i in (3,2,1,0)], True)]))
    fs.append(w.face('top', w.plane((0,0,H),(0,0,1),(1,0,0)),
        [([(rim[(i,H)], True) for i in (0,1,2,3)], True)]))
    # lateral faces between vertical edges at knot points 0, 1, 2; the third spans spans 2 and 3
    for name_f, spans in (('l0', [0]), ('l1', [1]), ('l2', [2, 3])):
        a = knots[spans[0]]; b = knots[(spans[-1]+1)%4]
        lp = [(rim[(i,0)], True) for i in spans]
        lp.append(e((b[0],b[1],0),(b[0],b[1],H)))
        lp += [(rim[(i,H)], False) for i in reversed(spans)]
        lp.append(e((a[0],a[1],H),(a[0],a[1],0)))
        fs.append(w.face(name_f, tube_s, [(lp, True)], True))
    write(name, w, [w.solid(fs)])

tube("control-tube.step", (5,0))
tube("tube-seam-inside-a-face.step", (0,-5))

# 5. leave out a named face: a box whose right face is held on a surface entity the reader does
#    not take (a SURFACE_REPLICA of a plane).
w = W(); edge_registry(w)
fs = []
for k, (pts, n, x) in box_faces(10, 20, 30).items():
    if k == 'right':
        base = w.plane(pts[0], n, x)
        op = w.add("CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',$,#%d,$,#%d,1.,$)" % (w.dir((1,0,0)), w.pt((0,0,0))))
        rep = w.add("SURFACE_REPLICA('',#%d,#%d)" % (base, op))
        lp = []
        for i in range(4):
            lp.append(w.edge(pts[i], pts[(i+1)%4]))
        fs.append(w.face('right', rep, [(lp, True)]))
    else:
        fs.append(poly_face(w, k, pts, n, x))
write("box-face-on-unread-surface.step", w, [w.solid(fs)])


# 6. cylinder: radius 5, height 10, seam at (5,0); variants with one face inside out.
def cylinder(fname, flip=None):
    w = W(); edge_registry(w)
    R, H = 5, 10
    def place(o, z=(0,0,1), x=(1,0,0)):
        return w.add("AXIS2_PLACEMENT_3D('',#%d,#%d,#%d)" % (w.pt(o), w.dir(z), w.dir(x)))
    cyl = w.add("CYLINDRICAL_SURFACE('',#%d,%s)" % (place((0,0,0)), num(R)))
    circ = {z: w.add("CIRCLE('',#%d,%s)" % (place((0,0,z)), num(R))) for z in (0, H)}
    ring = {z: w.curve_edge((R,0,z), (R,0,z), circ[z]) for z in (0, H)}
    seam = w.edge((R,0,0), (R,0,H))
    faces = []
    def face(name, surface, lp):
        same = True
        if flip == name:
            lp = [(x, not f) for x, f in reversed(lp)]; same = False
        faces.append(w.face(name, surface, [(lp, True)], same))
    face('bottom', w.plane((0,0,0),(0,0,-1),(1,0,0)), [(ring[0], False)])
    face('top', w.plane((0,0,H),(0,0,1),(1,0,0)), [(ring[H], True)])
    face('side', cyl, [(ring[0], True), seam, (ring[H], False), (seam[0], not seam[1])])
    write(fname, w, [w.solid(faces)])

cylinder("control-cylinder.step")
cylinder("cylinder-top-inside-out.step", flip='top')
cylinder("cylinder-side-inside-out.step", flip='side')

# 7. twisted roof: a bilinear patch z = 10 + 2 (x/10)(y/10) on straight edges, and the same patch
#    written over x in [10/64, 630/64] only.
def twisted(fname, a, b, flip=None):
    w = W(); edge_registry(w)
    X, Y = 10, 10
    zf = lambda x, y: 10 + F(2) * F(x) * F(y) / (X * Y)
    xs = [F(X) * a, F(X) * b]
    grid = [[(x, y, zf(x, y)) for y in (0, Y)] for x in xs]
    patch = w.bspline_surface(1, 1, grid, [2,2], [0,1], [2,2], [0,1])
    T = lambda x, y: (x, y, zf(x, y))
    e = w.edge
    fs = []
    fs.append(poly_face(w, 'bottom', [(0,0,0),(0,Y,0),(X,Y,0),(X,0,0)], (0,0,-1), (1,0,0), same=(flip!='bottom'), flip_loop=(flip=='bottom')))
    fs.append(poly_face(w, 'front', [(0,0,0),(X,0,0),T(X,0),T(0,0)], (0,-1,0), (1,0,0)))
    fs.append(poly_face(w, 'back', [(0,Y,0),T(0,Y),T(X,Y),(X,Y,0)], (0,1,0), (1,0,0)))
    fs.append(poly_face(w, 'left', [(0,0,0),T(0,0),T(0,Y),(0,Y,0)], (-1,0,0), (0,1,0)))
    fs.append(poly_face(w, 'right', [(X,0,0),(X,Y,0),T(X,Y),T(X,0)], (1,0,0), (0,1,0)))
    fs.append(w.face('roof', patch, [([e(T(0,0),T(X,0)), e(T(X,0),T(X,Y)), e(T(X,Y),T(0,Y)), e(T(0,Y),T(0,0))], True)]))
    write(fname, w, [w.solid(fs)])

twisted("control-twisted-roof.step", F(0), F(1))
twisted("twisted-roof-short-of-its-trims.step", F(1,64), F(63,64))


# 8. orientation: the first face written inside out (parity then turns every other face), and a
#    whole shell inside out, on a cylinder and on the twisted roof.
cylinder("cylinder-bottom-inside-out.step", flip='bottom')
def whole_inside_out(src, dst):
    import re
    t = open(os.path.join(out, src)).read()
    # flip every face: same_sense and loop order/orientations
    t = t.replace("ADVANCED_FACE(", "ADVANCED_FACE_X(")
    lines = t.split("\n")
    ents = {}
    for l in lines:
        m = re.match(r"#(\d+)=(.*);$", l)
        if m: ents[int(m.group(1))] = m.group(2)
    for k, v in list(ents.items()):
        if v.startswith("EDGE_LOOP("):
            refs = re.findall(r"#(\d+)", v)
            ents[k] = "EDGE_LOOP('',(%s))" % ",".join("#"+r for r in reversed(refs))
        elif v.startswith("ORIENTED_EDGE("):
            ents[k] = v.replace(".T.)", ".X.)").replace(".F.)", ".T.)").replace(".X.)", ".F.)")
        elif v.startswith("ADVANCED_FACE_X("):
            v = v.replace("ADVANCED_FACE_X(", "ADVANCED_FACE(")
            ents[k] = v[:-4] + (".F.)" if v.endswith(".T.)") else ".T.)")
    body = "".join("#%d=%s;\n" % (k, ents[k]) for k in sorted(ents))
    head, rest = t.split("DATA;\n", 1)
    open(os.path.join(out, dst), "w").write(head + "DATA;\n" + body + "ENDSEC;\nEND-ISO-10303-21;\n")
whole_inside_out("control-cylinder.step", "cylinder-all-inside-out.step")
whole_inside_out("control-twisted-roof.step", "twisted-roof-all-inside-out.step")
whole_inside_out("control-box.step", "box-all-inside-out.step")

twisted("twisted-roof-bottom-inside-out.step", F(0), F(1), flip='bottom')
