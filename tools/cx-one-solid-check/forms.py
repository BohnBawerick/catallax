"""Forms of my own, through every later step, on main and on the head.

usage: forms.py MAIN_PROBE HEAD_PROBE WORK OUT.json SET  (SET is ops or folds)
"""
import json, math, os, random, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent


def fmt(x):
    s = f"{x:.11f}".rstrip("0").rstrip(".")
    return "0" if s in ("-0", "") else s


def cage(points, faces, mirror=()):
    p, f = len(points), len(faces)
    out = {"form": 1, "points": [[fmt(c) for c in q] for q in points], "point_ids": list(range(1, p + 1)),
           "faces": [list(q) for q in faces], "face_ids": list(range(p + 1, p + f + 1)), "next_id": p + f + 1}
    if mirror:
        out["mirror"] = [{"axis": a, "points": pairs} for a, pairs in mirror]
    return out


def signed_volume(points, faces):
    total = 0.0
    for q in faces:
        for a, b, c in ((q[0], q[1], q[2]), (q[0], q[2], q[3])):
            x, y, z = points[a], points[b], points[c]
            total += (x[0] * (y[1] * z[2] - y[2] * z[1]) - x[1] * (y[0] * z[2] - y[2] * z[0])
                      + x[2] * (y[0] * z[1] - y[1] * z[0])) / 6.0
    return total


def torus(nu, nv, at):
    """A ring of faces: every point has four faces, so each face is a uniform bicubic."""
    points = [at(i, j) for i in range(nu) for j in range(nv)]
    p = lambda i, j: (i % nu) * nv + j % nv
    faces = [[p(i, j), p(i + 1, j), p(i + 1, j + 1), p(i, j + 1)] for i in range(nu) for j in range(nv)]
    if signed_volume(points, faces) < 0:
        faces = [q[::-1] for q in faces]
        flip = True
    else:
        flip = False
    return {"points": points, "faces": faces, "grid": (nu, nv, flip)}


def ring(nu, nv, R, r, shape=None):
    def at(i, j):
        u, v = 2 * math.pi * i / nu, 2 * math.pi * j / nv
        q = [(R + r * math.cos(v)) * math.cos(u), (R + r * math.cos(v)) * math.sin(u), r * math.sin(v)]
        return shape(u, v, q) if shape else q
    return torus(nu, nv, at)


def skin(cells):
    index, points, faces = {}, [], []
    for axis in range(3):
        u, v = (axis + 1) % 3, (axis + 2) % 3
        for side in (0, cells[axis]):
            for i in range(cells[u]):
                for j in range(cells[v]):
                    face = []
                    for di, dj in ((0, 0), (1, 0), (1, 1), (0, 1)):
                        q = [0, 0, 0]
                        q[axis], q[u], q[v] = side, i + di, j + dj
                        key = tuple(q)
                        if key not in index:
                            index[key] = len(points)
                            points.append([x / c for x, c in zip(q, cells)])
                        face.append(index[key])
                    if side == 0:
                        face.reverse()
                    faces.append(face)
    return points, faces


def block(cells, shape):
    """A box of cells over the unit cube, its points moved by shape."""
    points, faces = skin(cells)
    return {"points": [shape(*p) for p in points], "faces": faces}


def spindle(n, along, up):
    points = [[0, 0, 40 * up], [0, 0, -40 * up]]
    for i in range(n):
        for turn, z in ((0.0, 12.0), (0.5, -12.0)):
            a = 2 * math.pi * (i + turn) / n
            points.append([50 * math.cos(a) * along, 50 * math.sin(a), z * up])
    high = lambda i: 2 + 2 * (i % n)
    low = lambda i: 3 + 2 * (i % n)
    faces = [[0, high(i), low(i), high(i + 1)] for i in range(n)] + [[1, low(i + 1), high(i + 1), low(i)] for i in range(n)]
    return {"points": points, "faces": faces}


# The volume of a ring of uniform bicubics, worked here.
def gauss(n):
    out = []
    for k in range(1, n + 1):
        x = math.cos(math.pi * (k - 0.25) / (n + 0.5))
        for _ in range(100):
            a, b = 1.0, x
            for m in range(2, n + 1):
                a, b = b, ((2 * m - 1) * x * b - (m - 1) * a) / m
            d = n * (x * b - a) / (x * x - 1)
            x -= b / d
        out.append(((x + 1) / 2, 1.0 / ((1 - x * x) * d * d)))
    return out


G = gauss(8)


def cubic(t):
    s = 1 - t
    return ((s ** 3 / 6, (3 * t ** 3 - 6 * t * t + 4) / 6, (-3 * t ** 3 + 3 * t * t + 3 * t + 1) / 6, t ** 3 / 6),
            (-s * s / 2, (9 * t * t - 12 * t) / 6, (-9 * t * t + 6 * t + 3) / 6, t * t / 2))


def integrate(part, f):
    """The sum over the faces of f(point, normal) du dv."""
    nu, nv, flip = part["grid"]
    P = part["points"]
    total = 0.0
    rows = [(cubic(t), w) for t, w in G]
    for i in range(nu):
        for j in range(nv):
            c = [[P[((i - 1 + a) % nu) * nv + (j - 1 + b) % nv] for b in range(4)] for a in range(4)]
            for (bu, du), wu in rows:
                for (bv, dv), wv in rows:
                    s, su, sv = [0.0] * 3, [0.0] * 3, [0.0] * 3
                    for a in range(4):
                        for b in range(4):
                            q = c[a][b]
                            x, y, z = bu[a] * bv[b], du[a] * bv[b], bu[a] * dv[b]
                            for k in range(3):
                                s[k] += x * q[k]
                                su[k] += y * q[k]
                                sv[k] += z * q[k]
                    n = (su[1] * sv[2] - su[2] * sv[1], su[2] * sv[0] - su[0] * sv[2], su[0] * sv[1] - su[1] * sv[0])
                    total += wu * wv * f(s, n)
    return -total if flip else total


def volume_of(part):
    centre = [sum(p[k] for p in part["points"]) / len(part["points"]) for k in range(3)]
    return abs(integrate(part, lambda s, n: sum((s[k] - centre[k]) * n[k] for k in range(3)) / 3.0))


def bent_volume(part, oy, R):
    return abs(integrate(part, lambda s, n: (s[1] - oy) ** 2 / 2.0 * n[1])) / R


def catalogue():
    r = random.Random(1231)
    out = []

    def add(name, part, hole=None, mirror=()):
        out.append((name, part, hole, mirror))

    def tube(part):
        nu, nv, _ = part["grid"]
        ring0 = part["points"][:nv]
        centre = [sum(p[k] for p in ring0) / nv for k in range(3)]
        width = max(p[0] for p in ring0) - min(p[0] for p in ring0)
        return centre, width

    def add_ring(name, part):
        centre, width = tube(part)
        add(name, part, (centre[0], centre[1], 0.5 * width))

    # Handles and rings, 1 mm to 2 m.
    for k, (R, rr) in enumerate(((1.0, 0.25), (30, 9), (30, 24), (2000, 300), (80, 6))):
        add_ring(f"ring-{k}", ring(8, 6, R, rr))
    for k, (R, a) in enumerate(((40, 8), (40, 20), (1.2, 0.3))):
        add_ring(f"saddle-{k}", ring(10, 6, R, 0.28 * R, lambda u, v, q: [q[0], q[1], q[2] + a * math.cos(2 * u)]))
    for k, pull in enumerate((8.0, 18.0, 35.0)):
        add_ring(f"bump-{k}", ring(10, 8, 40, 7, lambda u, v, q: [q[0], q[1], q[2] + (pull if abs(u - math.pi / 2 * 2) < 0.1 and abs(v - math.pi / 2) < 0.1 else 0)]))
    for k, s in enumerate((12.0, 60.0)):
        add_ring(f"long-{k}", ring(12, 6, 20, 4, lambda u, v, q: [q[0] * s, q[1], q[2]]))
    for k, flat in enumerate((0.08, 0.01)):
        add_ring(f"flat-{k}", ring(8, 6, 50, 14, lambda u, v, q: [q[0], q[1], q[2] * flat]))
    for k in range(6):
        add_ring(f"edited-{k}", ring(9, 6, 45, 12, lambda u, v, q: [c + (r.uniform(-3, 3)) for c in q]))
    add_ring("ripple", ring(16, 8, 60, 10, lambda u, v, q: [q[0], q[1], q[2] + 3 * math.sin(4 * u) * math.cos(v)]))
    add_ring("crease-ring", ring(8, 8, 40, 10, lambda u, v, q: [q[0], q[1], min(q[2], 3.0)]))
    add_ring("square-tube", ring(12, 4, 40, 10))
    for k, (a, b) in enumerate(((1.0, 0.4), (3.0, 1.0), (0.5, 1.6))):
        add_ring(f"oval-{k}", ring(9, 6, 40, 9, lambda u, v, q: [q[0] * a, q[1] * b, q[2]]))
    for k, amp in enumerate((1.0, 3.0, 6.0)):
        add_ring(f"knobbly-{k}", ring(14, 8, 55, 11, lambda u, v, q: [q[0] + amp * math.sin(5 * u + v), q[1] + amp * math.cos(3 * u - v), q[2] + amp * math.sin(2 * u + 3 * v)]))
    for k, (nu, nv) in enumerate(((3, 3), (4, 3), (5, 4), (24, 12))):
        add_ring(f"grid-{k}", ring(nu, nv, 35, 9))
    add_ring("disc-ring", ring(10, 6, 22, 20, lambda u, v, q: [q[0], q[1], q[2] * 0.3]))
    add_ring("tall-ring", ring(8, 6, 25, 7, lambda u, v, q: [q[0], q[1], q[2] * 12]))
    add("spindle-3", spindle(3, 1, 1), (0, 0, 6))
    add("spindle-7-long", spindle(7, 30, 1), (0, 0, 8))
    add_ring("far-ring", ring(8, 6, 30, 9, lambda u, v, q: [q[0] + 1e5, q[1] - 4e4, q[2] + 7e3]))
    add_ring("tiny-ring", ring(8, 6, 0.6, 0.18))

    # Blocks: domes, saddles, one bump, long and thin, creased, edited.
    def add_block(name, cells, shape, mirror=()):
        part = block(cells, shape)
        xs = [p[0] for p in part["points"]]
        ys = [p[1] for p in part["points"]]
        add(name, part, ((max(xs) + min(xs)) / 2, (max(ys) + min(ys)) / 2,
                         0.25 * min(max(xs) - min(xs), max(ys) - min(ys))), mirror)

    box = lambda a, b, c: (lambda x, y, z: [a * (x - 0.5), b * (y - 0.5), c * z])
    dome = lambda a, b, h, t: (lambda x, y, z: [a * (x - 0.5), b * (y - 0.5), z * t + h * (1 - (2 * x - 1) ** 2) * (1 - (2 * y - 1) ** 2) * (0.3 + 0.7 * z)])
    for k, (a, h, t) in enumerate(((100, 30, 10), (1.0, 0.3, 0.1), (2000, 500, 200))):
        add_block(f"dome-{k}", (4, 4, 1), dome(a, a, h, t))
    for k, (a, h, t) in enumerate(((100, 25, 8), (2000, 200, 60), (1.0, 0.25, 0.08))):
        add_block(f"sheet-saddle-{k}", (4, 4, 1), lambda x, y, z, a=a, h=h, t=t: [a * (x - 0.5), a * (y - 0.5), z * t + h * ((2 * x - 1) ** 2 - (2 * y - 1) ** 2)])
    for k, h in enumerate((6.0, 25.0, 60.0)):
        add_block(f"one-bump-{k}", (4, 4, 1), lambda x, y, z, h=h: [100 * (x - 0.5), 80 * (y - 0.5), 8 * z + (h if z > 0 and x == 0.5 and y == 0.5 else 0)])
    add_block("long-thin", (10, 1, 1), box(1000, 3, 2))
    add_block("long-bent", (10, 1, 1), lambda x, y, z: [800 * x, 6 * (y - 0.5) + 60 * math.sin(2 * x), 4 * z])
    add_block("needle", (6, 1, 1), box(2000, 1, 1))
    add_block("cube-1mm", (1, 1, 1), box(1, 1, 1))
    add_block("cube-2m", (2, 2, 2), box(2000, 2000, 2000))
    add_block("plate", (6, 4, 1), box(200, 120, 3))
    add_block("creased", (4, 2, 1), lambda x, y, z: [100 * (x - 0.5), 60 * (y - 0.5), 12 * z + (10 if abs(x - 0.5) < 0.01 and z > 0 else 0)])
    for k in range(4):
        add_block(f"noisy-{k}", (3, 3, 2), lambda x, y, z: [90 * (x - 0.5) + r.uniform(-6, 6), 70 * (y - 0.5) + r.uniform(-6, 6), 40 * z + r.uniform(-6, 6)])
    add("spindle-5", spindle(5, 1, 1), (0, 0, 8))
    add("spindle-6-flat", spindle(6, 1, 0.1), (0, 0, 8))
    add("spindle-8-long", spindle(8, 8, 1), (0, 0, 8))
    # Symmetric cages that say so.
    part = block((2, 2, 1), box(60, 40, 20))
    where = {tuple(p): i for i, p in enumerate(part["points"])}
    pairs, seen = [], set()
    for i, p in enumerate(part["points"]):
        j = where[(-p[0], p[1], p[2])]
        if i not in seen:
            pairs.append([i, j])
            seen.update((i, j))
    add("mirrored-cage", part, (0, 0, 6), (("x", pairs),))
    return out


def recipes(part, hole, mirror):
    pts = part["points"]
    lo = [min(p[k] for p in pts) for k in range(3)]
    hi = [max(p[k] for p in pts) for k in range(3)]
    ext = [hi[k] - lo[k] for k in range(3)]
    big = max(ext)
    mid = [(hi[k] + lo[k]) / 2 for k in range(3)]
    form = {"id": "form", "op": "form", "cage": cage(pts, part["faces"], mirror)}
    pose = lambda at: {"rotation": ["1", "0", "0", "0"], "translation": [fmt(v) for v in at]}
    blk = lambda name, at, size: {"id": name, "op": "block", "size": [fmt(v) for v in size], "pose": pose(at)}
    boolean = lambda name, kind, target, tool: {"id": name, "op": "boolean", "kind": kind, "target": target, "tool": tool}
    hx, hy, hw = hole
    diameter = 0.6 * hw
    drill = lambda name, target, z: {"id": name, "op": "hole", "target": target, "diameter": fmt(diameter), "depth": "through",
                                     "tip": "flat", "at": [{"id": "h", "point": [fmt(hx), fmt(hy), fmt(z)], "direction": ["0", "0", "1"]}]}
    zc = mid[2] + 0.013 * ext[2]
    below = [lo[0] - 0.1 * big, lo[1] - 0.1 * big, zc - ext[2] - 0.2 * big]
    size = [ext[0] + 0.2 * big, ext[1] + 0.2 * big, ext[2] + 0.2 * big]
    cut = [blk("cut-tool", below, size), boolean("cut", "subtract", "form", "cut-tool")]
    out = {"open": [form]}
    out["hole"] = [form, drill("bore", "form", lo[2] - 0.2 * big)]
    out["cut"] = [form] + cut
    out["join"] = [form, blk("post", [hx - hw * 0.3, hy - hw * 0.3, lo[2] - 0.3 * big], [hw * 0.6, hw * 0.6, 0.3 * big + ext[2] / 2]),
                   boolean("joined", "union", "form", "post")]
    flat = {"step": "cut-tool", "role": "end"}
    wall = {"step": "bore", "role": {"hole": {"at": "h", "part": "wall"}}}
    out["round"] = [form] + cut + [drill("bore", "cut", zc), {"id": "rounded", "op": "fillet", "body": "bore",
                                    "radius": fmt(diameter * 0.08), "edges": [{"between": [flat, wall]}]}]
    first = len(pts) + 1
    out["shell"] = [form, {"id": "hollow", "op": "shell", "body": "form", "thickness": fmt(0.06 * min(ext)),
                           "open": [{"face": {"step": "form", "role": {"form": {"face": first}}}}]}]
    out["mirror"] = [form, {"id": "other", "op": "mirror", "body": "form", "keep_original": False,
                            "plane": {"point": ["0", "0", fmt(hi[2] + 0.3 * big)], "normal": ["0", "0", "1"]}}]
    R = 4 * big
    oy = mid[1] - R
    out["bend"] = [form, {"id": "bent", "op": "bend", "body": "form", "radius": fmt(R),
                          "axis": {"point": [fmt(mid[0]), fmt(oy), "0"], "direction": ["0", "0", "1"]},
                          "toward": ["0", "1", "0"]}]
    out["twist"] = [form, {"id": "turned", "op": "twist", "body": "form",
                           "axis": {"point": [fmt(mid[0]), fmt(mid[1]), fmt(mid[2])], "direction": ["0", "0", "1"]},
                           "angle": "15", "length": fmt(big)}]
    return out, {"chord": big / 1500.0, "oy": float(fmt(oy)), "R": float(fmt(R))}


def folds():
    """Cages near and past running into themselves."""
    r = random.Random(77)
    out = []
    add = lambda name, part: out.append((name, part))
    gaps = (8, 3, 1, 0.3, 0.1, 0.03, 0.01, 1e-3, 1e-4, 1e-5, 0, -1e-5, -1e-3, -0.03, -0.3, -1, -3, -8)
    for k, g in enumerate(gaps):
        add(f"pinch-{k}", block((3, 3, 1), lambda x, y, z: [60 * (x - 0.5), 60 * (y - 0.5), 20 * z if not (0.2 < x < 0.8 and 0.2 < y < 0.8) else (z - 0.5) * 2 * g + 10]))
    for k, g in enumerate((0.0, 1e-5, -1e-5, 0.01, -0.01)):
        add(f"waist-{k}", block((4, 4, 1), lambda x, y, z: [60 * (x - 0.5), 60 * (y - 0.5), (2 * z - 1) * (g if x == 0.5 and y == 0.5 else 10)]))
    for k, ratio in enumerate((1.6, 1.3, 1.15, 1.05, 1.0, 0.98, 0.95, 0.92, 0.9, 0.88, 0.86, 0.84, 0.8, 0.75, 0.7, 0.5)):
        add(f"closing-ring-{k}", ring(8, 6, 10 * ratio, 10))
    for k, h in enumerate((30, 14, 11, 10, 9, 8.5, 8, 7, 6, 5, 3, 1, 0.1, 0)):
        def eight(i, j, h=h):
            u, v = 2 * math.pi * i / 16, 2 * math.pi * j / 6
            c = [60 * math.sin(u), 30 * math.sin(2 * u), h * math.cos(u)]
            d = [60 * math.cos(u), 60 * math.cos(2 * u), 0]
            n = math.hypot(d[0], d[1])
            side = [-d[1] / n, d[0] / n, 0]
            return [c[0] + 5 * math.cos(v) * side[0], c[1] + 5 * math.cos(v) * side[1], c[2] + 5 * math.sin(v)]
        add(f"eight-{k}", torus(16, 6, eight))
    for k, delta in enumerate((1.0, 0.6, 0.4, 0.3, 0.25, 0.2, 0.15, 0.1, 0.05, 0.02, 0.0, -0.05, -0.2)):
        for tag, drift in (("", 0.0), ("-off", 1.7)):
            def bent(x, y, z, delta=delta, drift=drift):
                a = x * (2 * math.pi - delta)
                rad = 40 + 10 * (y - 0.5) + drift * x
                return [rad * math.cos(a), rad * math.sin(a), 10 * z + drift * x]
            add(f"c{tag}-{k}", block((12, 1, 1), bent))
    for k in range(70):
        amp = 4 + 14 * (k % 10) / 10.0
        add(f"rand-box-{k}", block((2, 2, 2), lambda x, y, z: [40 * x + r.uniform(-amp, amp), 40 * y + r.uniform(-amp, amp), 40 * z + r.uniform(-amp, amp)]))
    for k in range(40):
        amp = 2 + 10 * (k % 8) / 8.0
        add(f"rand-ring-{k}", ring(8, 5, 30, 9, lambda u, v, q: [c + r.uniform(-amp, amp) for c in q]))
    for k in range(30):
        g = r.uniform(-4, 4)
        add(f"fold-face-{k}", block((1, 1, 1), lambda x, y, z: [20 * x + r.uniform(-14, 14), 20 * y + r.uniform(-14, 14), 20 * z + r.uniform(-14, 14)]))
    # The nearer cases again, stretched, turned and far off.
    more = []
    turn = [[-0.6, 0.0, 0.8], [0.64, -0.6, 0.48], [0.48, 0.8, 0.36]]
    for name, part in out:
        if name.split("-")[0] in ("pinch", "waist", "closing", "eight") and int(name.split("-")[-1]) % 2 == 0:
            for tag, f in (("long", lambda p: [1000 * p[0], p[1], p[2]]),
                           ("flat", lambda p: [p[0], p[1], 0.001 * p[2]]),
                           ("turned", lambda p: [sum(turn[i][j] * p[j] for j in range(3)) + 1e5 for i in range(3)])):
                moved = dict(part, points=[f(p) for p in part["points"]])
                if signed_volume(moved["points"], moved["faces"]) > 0:
                    more.append((f"{name}-{tag}", moved))
    return out + more


def tiny():
    """Forms near the limits of size and wall."""
    out = []
    add = lambda name, part: out.append((name, part))
    plate = lambda a, t, far=0.0: block((3, 3, 1), lambda x, y, z: [a * x + far, a * y + far, t * z + far])
    for k, t in enumerate((1, 0.1, 0.01, 1e-3, 2e-4, 1e-4, 5e-5, 2e-5, 1e-5, 1e-6, 1e-7)):
        add(f"thin-{k}", plate(100.0, t))
        add(f"thinfar-{k}", plate(100.0, t, 1e5))
    for k, a in enumerate((10, 1, 0.1, 0.01, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5, 1e-6, 1e4, 1e6)):
        add(f"cube-{k}", block((1, 1, 1), lambda x, y, z: [a * x, a * y, a * z]))
        add(f"cubefar-{k}", block((1, 1, 1), lambda x, y, z: [a * x + 2e5, a * y + 2e5, a * z + 2e5]))
    for k, r in enumerate((1, 0.01, 1e-3, 1e-4, 2e-5, 5e-6, 1e-6)):
        add(f"wire-{k}", ring(8, 6, 100, r))
    for k, up in enumerate((0.01, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8)):
        add(f"wafer-{k}", spindle(6, 1, up))
    for k, g in enumerate((0.1, 1e-3, 1e-4, 3e-5, 1e-5, 1e-6, 0)):
        add(f"slit-{k}", block((4, 4, 1), lambda x, y, z: [100 * x, 100 * y, (10 * z if x != 0.5 else (z - 0.5) * g + 5)]))
    return out


def families():
    """(name, cage maker, a value the head takes, a value it refuses or a smaller one, by ratio)."""
    def pinch(g):
        return block((3, 3, 1), lambda x, y, z: [60 * (x - 0.5), 60 * (y - 0.5), 20 * z if not (0.2 < x < 0.8 and 0.2 < y < 0.8) else (z - 0.5) * 2 * g + 10])

    def eight(h):
        def at(i, j):
            u, v = 2 * math.pi * i / 16, 2 * math.pi * j / 6
            c = [60 * math.sin(u), 30 * math.sin(2 * u), h * math.cos(u)]
            d = [60 * math.cos(u), 60 * math.cos(2 * u), 0]
            n = math.hypot(d[0], d[1])
            side = [-d[1] / n, d[0] / n, 0]
            return [c[0] + 5 * math.cos(v) * side[0], c[1] + 5 * math.cos(v) * side[1], c[2] + 5 * math.sin(v)]
        return torus(16, 6, at)

    def cee(delta, thick=10.0):
        def bent(x, y, z):
            a = x * (2 * math.pi - delta)
            rad = 40 + thick * (y - 0.5)
            return [rad * math.cos(a), rad * math.sin(a), 10 * z + 1.7 * x]
        part = block((12, 1, 1), bent)
        if signed_volume(part["points"], part["faces"]) < 0:
            part["faces"] = [q[::-1] for q in part["faces"]]
        return part

    closing = lambda ratio: ring(8, 6, 10 * ratio, 10)
    flat = lambda t: block((3, 3, 1), lambda x, y, z: [100 * x, 100 * y, t * z])
    dome = lambda t: block((4, 4, 1), lambda x, y, z: [100 * x, 100 * y, t * z + 30 * (1 - (2 * x - 1) ** 2) * (1 - (2 * y - 1) ** 2)])
    saddle = lambda t: block((4, 4, 1), lambda x, y, z: [100 * x, 100 * y, t * z + 20 * ((2 * x - 1) ** 2 - (2 * y - 1) ** 2)])
    bent_strip = lambda t: block((8, 1, 1), lambda x, y, z: [100 * x, 10 * y, t * z + 40 * math.sin(3 * x)])
    lens = lambda t: block((3, 3, 1), lambda x, y, z: [100 * x, 100 * y, (10 * z if x in (0, 1) or y in (0, 1) else t * z + 5)])
    return [("pinch", pinch, -0.3, -1.0, False), ("eight", eight, 5.0, 3.0, False), ("closing", closing, 0.84, 0.8, False),
            ("cee", cee, 1.0, -0.6, False), ("cee-thin", lambda d: cee(d, 0.001), 1.0, -0.6, False),
            ("flat", flat, 1.0, 1e-12, True), ("dome", dome, 1.0, 1e-12, True), ("saddle", saddle, 1.0, 1e-12, True),
            ("strip", bent_strip, 1.0, 1e-12, True), ("lens", lens, 0.5, -3.0, False),
            ("small", lambda s: block((1, 1, 1), lambda x, y, z: [s * x, s * y, s * z]), 1.0, 1e-9, True)]


def cross(main_bin, head_bin, work, out):
    """Each build's saved file of a near-touching form, read by each build."""
    readers = {"main": str(Path(main_bin).parent / "main-guard"), "head": str(Path(main_bin).parent / "head-guard")}
    made = {name: make for name, make, *_ in families()}
    cases = [("cee-thin", v) for v in (0.2, 1e-17, -0.05, -0.075, -0.0875, -0.089)]
    cases += [("cee", v) for v in (0.2, 1e-17, -0.075)]
    cases += [("eight", v) for v in (4.25774, 4.257738748565316)]
    cases += [("closing", v) for v in (0.835, 0.8333349609374999, 0.8333333358, 0.8333333333581686)]
    rows = []
    for k, (name, value) in enumerate(cases):
        part = made[name](value)
        pts = part["points"]
        big = max(max(p[i] for p in pts) - min(p[i] for p in pts) for i in range(3))
        built = {"open": [{"id": "form", "op": "form", "cage": cage(pts, part["faces"])}]}
        for writer, binary in (("main", main_bin), ("head", head_bin)):
            saves = work / f"{k}-{writer}"
            saves.mkdir(parents=True, exist_ok=True)
            answer = probe(binary, {"recipes": built, "saves": str(saves), "chord": fmt(big / 200.0)}, saves / "job.json", 900)["open"]
            files = answer.pop("files", None)
            row = {"case": name, "value": value, "writer": writer, "made": answer}
            if files:
                row["occ"] = occ("judge.py", files[0])
                for reader, guard in readers.items():
                    job = saves / f"read-{reader}.json"
                    job.write_text(json.dumps({"file": files[0], "steps": {"open": None}, "chord": fmt(big / 200.0), "saves": str(saves / reader)}))
                    (saves / reader).mkdir(exist_ok=True)
                    try:
                        p = subprocess.run([guard, str(job)], capture_output=True, text=True, timeout=900)
                        row["read-" + reader] = [json.loads(line)["answer"] for line in p.stdout.splitlines() if line.startswith("{")][0]
                        row["read-" + reader].pop("files", None)
                    except (subprocess.TimeoutExpired, IndexError, ValueError, KeyError) as error:
                        row["read-" + reader] = {"is": "refused", "code": type(error).__name__}
            print(json.dumps(row)[:600], flush=True)
            rows.append(row)
    Path(out).write_text(json.dumps(rows, indent=1))


def bisect(main_bin, head_bin, work, out):
    def family(item):
        name, make, good, bad, ratio = item
        rows = []
        for step in range(30):
            mid = math.sqrt(good * bad) if ratio else (good + bad) / 2
            part = make(mid)
            pts = part["points"]
            big = max(max(p[k] for p in pts) - min(p[k] for p in pts) for k in range(3))
            built = {"open": [{"id": "form", "op": "form", "cage": cage(pts, part["faces"])}]}
            row = {"id": f"{name}-{step}", "value": mid}
            for side, binary in (("main", main_bin), ("head", head_bin)):
                saves = work / name / f"{step}-{side}"
                saves.mkdir(parents=True, exist_ok=True)
                found = probe(binary, {"recipes": built, "saves": str(saves), "chord": fmt(max(big / 200.0, 1e-6))}, saves / "job.json", 600)
                answer = found["open"]
                files = answer.pop("files", None)
                if files:
                    answer["saved"] = [occ("judge.py", f) for f in files]
                    for f in files:
                        os.unlink(f)
                row[side] = found
            rows.append(row)
            if row["head"]["open"].get("is") == "refused":
                bad = mid
            else:
                good = mid
            print(name, step, mid, row["main"]["open"].get("code") or "ok", row["head"]["open"].get("code") or "ok", flush=True)
        return rows

    with ThreadPoolExecutor(2) as pool:
        rows = [row for found in pool.map(family, families()) for row in found]
    Path(out).write_text(json.dumps(rows, indent=1))


def probe(binary, job, path, limit):
    path.write_text(json.dumps(job))
    try:
        p = subprocess.run([binary, str(path)], capture_output=True, text=True, timeout=limit)
    except subprocess.TimeoutExpired as error:
        text = error.stdout or ""
        text = text.decode() if isinstance(text, bytes) else text
        stopped = "timeout"
    else:
        text, stopped = p.stdout, (None if p.returncode == 0 else "died " + p.stderr[-300:])
    found = {}
    for line in text.splitlines():
        try:
            row = json.loads(line)
            found[row["step"]] = row["answer"]
        except (ValueError, KeyError):
            pass
    for name in job["recipes"]:
        found.setdefault(name, {"is": "refused", "code": stopped or "missing"})
    return found


def occ(script, path):
    try:
        p = subprocess.run([sys.executable, str(HERE / script), path], capture_output=True, text=True, timeout=120)
    except subprocess.TimeoutExpired:
        return {"read": False, "error": "timeout"}
    for line in p.stdout.splitlines():
        try:
            row = json.loads(line)
        except ValueError:
            continue
        row.pop("path", None)
        return row
    return {"read": False, "error": "no answer"}


def one(args):
    main_bin, head_bin, work, name, built, info, kind = args
    row = {"id": name}
    for side, binary in (("main", main_bin), ("head", head_bin)):
        saves = work / name / side
        saves.mkdir(parents=True, exist_ok=True)
        job = {"recipes": built, "saves": str(saves), "chord": fmt(max(info["chord"], 0.000001))}
        found = probe(binary, job, work / name / f"{side}.json", 900)
        for answer in found.values():
            files = answer.pop("files", None)
            if files:
                answer["saved"] = [occ("judge.py", f) for f in files]
                if kind != "ops":
                    answer["selfx"] = occ("selfx.py", files[0])
        row[side] = found
    for f in (work / name).rglob("*.step"):
        f.unlink()
    print(name, {s: row["head"][s].get("code") or "ok" for s in row["head"]} if kind == "ops" else
          (row["main"]["open"].get("code") or "ok", row["head"]["open"].get("code") or "ok"), flush=True)
    return row


def main():
    main_bin, head_bin, work, out, kind = sys.argv[1:6]
    part_of = None
    if "-" in kind:
        kind, part_of = kind.split("-")
        part_of = int(part_of)
    work = Path(work)
    if kind == "bisect":
        return bisect(main_bin, head_bin, work, out)
    if kind == "cross":
        return cross(main_bin, head_bin, work, out)
    shell_only = kind == "shell"
    if shell_only:
        kind = "ops"
    tasks = []
    if kind == "ops":
        for name, part, hole, mirror in catalogue():
            built, info = recipes(part, hole, mirror)
            if shell_only:
                built = {"shell": built["shell"]}
            extra = {}
            if "grid" in part:
                extra = {"own": volume_of(part), "own_bend": bent_volume(part, info["oy"], info["R"])}
            tasks.append(((main_bin, head_bin, work, name, built, info, kind), extra))
    else:
        for name, part in (tiny() if kind == "tiny" else folds()):
            pts = part["points"]
            big = max(max(p[k] for p in pts) - min(p[k] for p in pts) for k in range(3))
            built = {"open": [{"id": "form", "op": "form", "cage": cage(pts, part["faces"])}]}
            tasks.append(((main_bin, head_bin, work, name, built, {"chord": big / 200.0}, kind), {}))
    if part_of is not None:
        tasks = tasks[part_of::4]
    print("cases", len(tasks), flush=True)
    with ThreadPoolExecutor(2) as pool:
        rows = list(pool.map(one, [t for t, _ in tasks]))
    for row, (_, extra) in zip(rows, tasks):
        row.update(extra)
    Path(out).write_text(json.dumps(rows, indent=1))


if __name__ == "__main__":
    main()
