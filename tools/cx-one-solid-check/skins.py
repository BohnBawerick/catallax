"""Move single-patch skins on two builds and measure every result against the original."""
import json, math, random, re, subprocess, sys
from pathlib import Path


def clamped(degree, count):
    inner = count - degree - 1
    return [0.0] * (degree + 1) + [i / (inner + 1) for i in range(1, inner + 1)] + [1.0] * (degree + 1)


def surface(degrees, controls, weights=None, knots=None):
    count = [len(controls), len(controls[0])]
    knots = knots or [clamped(degrees[0], count[0]), clamped(degrees[1], count[1])]
    return {"degrees": degrees, "knots": knots, "controls": controls, "weights": weights}


def text(s):
    out = ["vertices 4"]
    c = s["controls"]
    w = s["weights"]
    n, m = len(c), len(c[0])
    num = lambda x: repr(float(x))
    point = lambda p: " ".join(num(x) for x in p)
    out += [point(p) for p in (c[0][0], c[n - 1][0], c[n - 1][m - 1], c[0][m - 1])]
    edges = [
        (0, [c[i][0] for i in range(n)], w and [w[i][0] for i in range(n)], (0, 1)),
        (1, [c[n - 1][j] for j in range(m)], w and [w[n - 1][j] for j in range(m)], (1, 2)),
        (0, [c[i][m - 1] for i in range(n)], w and [w[i][m - 1] for i in range(n)], (3, 2)),
        (1, [c[0][j] for j in range(m)], w and [w[0][j] for j in range(m)], (0, 3)),
    ]
    out.append("edges 4")
    row = lambda r: str(len(r)) + " " + " ".join(num(x) for x in r)
    for axis, controls, weights, ends in edges:
        out.append(str(s["degrees"][axis]))
        out.append(row(s["knots"][axis]))
        out.append(str(len(controls)))
        out += [point(p) for p in controls]
        out.append("1 " + " ".join(num(x) for x in weights) if weights else "0")
        out.append(f"0.0 1.0 {ends[0]} {ends[1]} 0.0")
    out.append("faces 1")
    out.append(f"{s['degrees'][0]} {s['degrees'][1]}")
    out.append(row(s["knots"][0]))
    out.append(row(s["knots"][1]))
    out.append(f"{n} {m}")
    out += [point(p) for r in c for p in r]
    out.append("1 " + " ".join(num(x) for r in w for x in r) if w else "0")
    out.append("1 1")
    out.append("4 0 1 1 1 2 0 3 0")
    return "\n".join(out) + "\n"


def read(path):
    words = iter(Path(path).read_text().split())
    f = lambda: float(next(words))
    n = lambda: int(next(words))
    assert next(words) == "vertices"
    for _ in range(n() * 3):
        next(words)
    assert next(words) == "edges"
    for _ in range(n()):
        n()
        for _ in range(n()):
            next(words)
        count = n()
        for _ in range(3 * count):
            next(words)
        if n() == 1:
            for _ in range(count):
                next(words)
        for _ in range(5):
            next(words)
    assert next(words) == "faces"
    faces = []
    for _ in range(n()):
        degrees = [n(), n()]
        knots = []
        for _ in range(2):
            knots.append([f() for _ in range(n())])
        count = [n(), n()]
        controls = [[[f(), f(), f()] for _ in range(count[1])] for _ in range(count[0])]
        weights = None
        if n() == 1:
            weights = [[f() for _ in range(count[1])] for _ in range(count[0])]
        n()
        for _ in range(n()):
            for _ in range(2 * n()):
                next(words)
        faces.append({"degrees": degrees, "knots": knots, "controls": controls, "weights": weights})
    return faces


def basis(degree, knots, count, t):
    lo, hi = degree, count
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if knots[mid] <= t:
            lo = mid
        else:
            hi = mid
    row = [1.0]
    for d in range(1, degree + 1):
        new = [0.0] * (d + 1)
        for i, value in enumerate(row):
            k = lo - d + 1 + i
            share = (t - knots[k]) / (knots[k + d] - knots[k])
            new[i] += value * (1 - share)
            new[i + 1] += value * share
        row = new
    return lo - degree, row


def at(s, u, v):
    c, w = s["controls"], s["weights"]
    i0, bu = basis(s["degrees"][0], s["knots"][0], len(c), u)
    j0, bv = basis(s["degrees"][1], s["knots"][1], len(c[0]), v)
    x = y = z = total = 0.0
    for i, a in enumerate(bu):
        for j, b in enumerate(bv):
            k = a * b * (w[i0 + i][j0 + j] if w else 1.0)
            p = c[i0 + i][j0 + j]
            x += k * p[0]
            y += k * p[1]
            z += k * p[2]
            total += k
    return (x / total, y / total, z / total)


def domain(s):
    return [[s["knots"][k][s["degrees"][k]], s["knots"][k][-s["degrees"][k] - 1]] for k in range(2)]


def nearest(s, p, grid):
    d = domain(s)
    n = len(grid) - 1
    best = min((math.dist(q, p), u, v) for row in grid for (u, v, q) in row)
    g, u, v = best
    step = [(d[0][1] - d[0][0]) / n, (d[1][1] - d[1][0]) / n]
    for _ in range(300):
        moved = False
        for a, b in ((1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, -1), (1, -1), (-1, 1)):
            x = min(max(u + a * step[0], d[0][0]), d[0][1])
            y = min(max(v + b * step[1], d[1][0]), d[1][1])
            h = math.dist(at(s, x, y), p)
            if h < g:
                g, u, v, moved = h, x, y, True
        if not moved:
            step = [step[0] / 2, step[1] / 2]
            if step[0] < 1e-9 and step[1] < 1e-9:
                break
    return g


def grid_of(s, n):
    d = domain(s)
    us = [d[0][0] + (d[0][1] - d[0][0]) * i / n for i in range(n + 1)]
    vs = [d[1][0] + (d[1][1] - d[1][0]) * j / n for j in range(n + 1)]
    return [[(u, v, at(s, u, v)) for v in vs] for u in us]


def skins():
    r = random.Random(20261231)
    out = []
    h = math.sqrt(0.5)
    for k, size in enumerate((0.05, 1.0, 40.0, 3000.0)):
        for t, (degrees, count) in enumerate((([3, 3], [5, 6]), ([2, 3], [7, 4]), ([3, 2], [4, 9]), ([1, 3], [2, 7]), ([4, 4], [6, 5]))):
            c = [[[size * i / (count[0] - 1), size * j / (count[1] - 1), 0.08 * size * (r.random() - 0.5)] for j in range(count[1])] for i in range(count[0])]
            out.append((f"bumpy-{k}-{t}", surface(degrees, c), size))
    for k, (radius, far) in enumerate(((2.0, 0.0), (25.0, 0.0), (0.1, 0.0), (10.0, 1e5), (7.0, 1e6))):
        arc = [(1.0, 0.0, 1.0), (1.0, 1.0, h), (0.0, 1.0, 1.0)]
        cyl = [[[far + radius * x, far + radius * y, 2 * radius * j] for j in range(2)] for x, y, _ in arc]
        out.append((f"cylinder-{k}", surface([2, 1], cyl, [[w, w] for _, _, w in arc]), radius))
        sweep = [[[far + radius * x, radius * y, 2 * radius * j / 3 + 0.1 * radius * math.sin(j)] for j in range(4)] for x, y, _ in arc]
        out.append((f"waved-{k}", surface([2, 3], sweep, [[w] * 4 for _, _, w in arc]), radius))
        ball, weights = [], []
        lat = [(math.cos(0.4), -math.sin(0.4), 1.0), (1.0 / math.cos(0.4), 0.0, math.cos(0.4)), (math.cos(0.4), math.sin(0.4), 1.0)]
        for rr, z, wl in lat:
            ball.append([[far + radius * rr * x, radius * rr * y, radius * z] for x, y, _ in arc])
            weights.append([wl * w for _, _, w in arc])
        out.append((f"ball-{k}", surface([2, 2], ball, weights), radius))
    for k, (long, wide) in enumerate(((500.0, 0.5), (50.0, 0.01), (2000.0, 3.0))):
        c = [[[long * i / 6, wide * j / 2, 0.01 * long * math.sin(i) + 0.05 * wide * r.random()] for j in range(3)] for i in range(7)]
        out.append((f"thin-{k}", surface([3, 2], c), wide))
    return out


def run(binary, path, distance, out):
    try:
        p = subprocess.run([binary, path, repr(distance), out], capture_output=True, text=True, timeout=300)
    except subprocess.TimeoutExpired:
        return "timeout"
    return p.stdout.strip() or ("died " + p.stderr[-200:])


def judge(original, grid, moved, distance):
    """The largest difference between a moved surface's distance to the original and the asked one."""
    worst = 0.0
    for face in read(moved):
        for row in grid_of(face, 6):
            for _, _, q in row:
                worst = max(worst, abs(nearest(original, q, grid) - abs(distance)))
    return worst


def main():
    main_bin, head_bin, work = sys.argv[1], sys.argv[2], Path(sys.argv[3])
    work.mkdir(parents=True, exist_ok=True)
    rows = []
    for name, s, size in skins():
        path = work / f"{name}.txt"
        path.write_text(text(s))
        grid = grid_of(s, 60)
        for label, share in (("in", -0.03), ("out", 0.03), ("deep", -0.4)):
            distance = share * size
            row = {"skin": name, "way": label, "distance": distance}
            results = {}
            for side, binary in (("main", main_bin), ("head", head_bin)):
                out = work / f"{name}-{label}-{side}.out"
                said = run(binary, str(path), distance, str(out))
                row[side] = said
                if out.exists():
                    results[side] = out
            if "head" in results:
                row["head_off"] = judge(s, grid, results["head"], distance)
            if "main" in results:
                same = "head" in results and results["main"].read_text() == results["head"].read_text()
                row["main_off"] = row["head_off"] if same else judge(s, grid, results["main"], distance)
            if len(results) == 2:
                a, b = read(results["main"]), read(results["head"])
                row["same_text"] = results["main"].read_text() == results["head"].read_text()
                if len(a) == len(b):
                    apart = 0.0
                    for fa, fb in zip(a, b):
                        for ra, rb in zip(grid_of(fa, 9), grid_of(fb, 9)):
                            apart = max(apart, max(math.dist(x[2], y[2]) for x, y in zip(ra, rb)))
                    row["apart"] = apart
            rows.append(row)
            print(json.dumps(row), flush=True)
    Path(sys.argv[4]).write_text(json.dumps(rows, indent=1))


if __name__ == "__main__":
    main()
