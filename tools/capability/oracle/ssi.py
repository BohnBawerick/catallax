"""An independent judge for SSI corpus answers, written from the corpus's
documented verdict rules and using only the standard library.

It compares the runner's sampled answer with the corpus's truth curves and
points: every truth branch must be covered, nothing may lie off the truth,
the connected components and their free ends must match, and every output
point must lie on both exact surfaces within the accuracy tolerance.
"""
import math

ACCURACY = 1e-5   # ten times the 1e-6 approximation tolerance the runner is asked for


def dist(a, b):
    return math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)))


def seg_dist(p, a, b):
    d = [b[i] - a[i] for i in range(3)]
    dd = sum(x * x for x in d)
    t = 0.0 if dd == 0 else max(0.0, min(1.0, sum((p[i] - a[i]) * d[i] for i in range(3)) / dd))
    return dist(p, [a[i] + t * d[i] for i in range(3)])


class Index:
    """Segments and points in a uniform grid; distances beyond the search radius come back as infinity."""

    def __init__(self, polylines, points, cell):
        self.cell = cell
        self.items = []
        self.grid = {}
        for poly in polylines:
            if len(poly) == 1:
                poly = [poly[0], poly[0]]
            for a, b in zip(poly, poly[1:]):
                self.add((a, b))
        for p in points:
            self.add((p, p))

    def key(self, p):
        return tuple(math.floor(x / self.cell) for x in p)

    def add(self, item):
        k = len(self.items)
        self.items.append(item)
        a, b = item
        n = max(1, math.ceil(dist(a, b) / self.cell) * 2)
        for j in range(n + 1):
            t = j / n
            self.grid.setdefault(self.key([a[i] + t * (b[i] - a[i]) for i in range(3)]), set()).add(k)

    def query(self, p, radius):
        reach = max(1, math.ceil(radius / self.cell))
        k = self.key(p)
        best = math.inf
        seen = set()
        for dx in range(-reach, reach + 1):
            for dy in range(-reach, reach + 1):
                for dz in range(-reach, reach + 1):
                    for item in self.grid.get((k[0] + dx, k[1] + dy, k[2] + dz), ()):
                        if item not in seen:
                            seen.add(item)
                            best = min(best, seg_dist(p, *self.items[item]))
        return best


def sample(poly, limit=1000):
    step = max(1, len(poly) // limit)
    return poly[::step] + ([poly[-1]] if (len(poly) - 1) % step else [])


def diameter(points):
    lo = [min(p[i] for p in points) for i in range(3)]
    hi = [max(p[i] for p in points) for i in range(3)]
    return dist(lo, hi)


def signature(curves, points, join):
    """Sorted component descriptions: 'point', or 'curve' with its number of free ends.

    Curves join when any part of one comes within the join tolerance of the
    other, as the corpus groups them, so branches that cross are one component.
    """
    items = len(curves) + len(points)
    parent = list(range(items))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    span = diameter([q for c in curves for q in c] + points) if (curves or points) else 1.0
    cell = max(join * 4, span / 200)
    indexes = [Index([c], [], cell) for c in curves]
    for i in range(len(curves)):
        for j in range(i + 1, len(curves)):
            if min(indexes[j].query(q, join) for q in sample(curves[i], 400)) <= join:
                parent[find(i)] = find(j)
    for k, p in enumerate(points):
        for i in range(len(curves)):
            if indexes[i].query(p, join) <= join:
                parent[find(len(curves) + k)] = find(i)
        for m in range(k + 1, len(points)):
            if dist(p, points[m]) <= join:
                parent[find(len(curves) + k)] = find(len(curves) + m)
    free = []
    for i, c in enumerate(curves):
        if dist(c[0], c[-1]) <= join and diameter(c) > 2 * join:
            free.append(0)
            continue
        arc = [0.0]
        for a, b in zip(c, c[1:]):
            arc.append(arc[-1] + dist(a, b))
        count = 0
        for end, at in ((c[0], 0.0), (c[-1], arc[-1])):
            glued = any(indexes[j].query(end, join) <= join for j in range(len(curves)) if j != i)
            if not glued:
                glued = any(abs(s - at) > 3 * join and dist(q, end) <= join for q, s in zip(c, arc))
            count += 0 if glued else 1
        free.append(count)
    components = {}
    for i in range(items):
        components.setdefault(find(i), []).append(i)
    out = []
    for members in components.values():
        curves_in = [i for i in members if i < len(curves)]
        out.append('point' if not curves_in else f'curve(free_ends={sum(free[i] for i in curves_in)})')
    return sorted(out)


def surface_distance(truth, p):
    kind = truth['kind']
    if kind == 'plane':
        n = truth['normal']
        norm = math.sqrt(sum(x * x for x in n))
        return abs(sum((p[i] - truth['point'][i]) * n[i] for i in range(3))) / norm
    if kind == 'sphere':
        return abs(dist(p, truth['center']) - truth['radius'])
    if kind in ('cylinder', 'cone', 'torus'):
        a = truth['axis']
        na = math.sqrt(sum(x * x for x in a))
        a = [x / na for x in a]
        q = [p[i] - truth['point'][i] for i in range(3)]
        h = sum(q[i] * a[i] for i in range(3))
        rho = dist(q, [h * a[i] for i in range(3)])
        if kind == 'cylinder':
            return abs(rho - truth['radius'])
        if kind == 'cone':
            al = math.radians(truth['half_angle_deg'])
            return abs(rho * math.cos(al) - h * math.sin(al))
        return abs(math.hypot(rho - truth['R'], h) - truth['r'])
    if kind == 'heightfield':
        c = truth['coeffs']
        ax = truth.get('axes', [0, 1, 2])
        x, y, z = p[ax[0]], p[ax[1]], p[ax[2]]
        h = hx = hy = 0.0
        for i, row in enumerate(c):
            for j, cij in enumerate(row):
                if cij:
                    h += cij * x ** i * y ** j
                    if i:
                        hx += cij * i * x ** (i - 1) * y ** j
                    if j:
                        hy += cij * j * x ** i * y ** (j - 1)
        return abs(z - h) / math.sqrt(1 + hx * hx + hy * hy)
    if kind in ('quadric', 'ellipsoid'):
        A, abc, c = truth['axes'], truth['abc'], truth['center']
        signs = truth.get('signs', [1, 1, 1])
        L = [sum((p[j] - c[j]) * A[i][j] for j in range(3)) / abc[i] for i in range(3)]
        E = sum(signs[i] * L[i] * L[i] for i in range(3)) - 1
        grad = [sum(2 * signs[i] * L[i] / abc[i] * A[i][j] for i in range(3)) for j in range(3)]
        return abs(E) / math.sqrt(sum(g * g for g in grad))
    return None


def judge(case, out):
    """Four check records, or None when the runner did not answer."""
    exp = case['expected']
    cov = case.get('cov_tol', 1e-3)
    if case.get('ill_cond'):
        cov = max(cov, min(0.5, 2 * ACCURACY * case['ill_cond']))
    join = case.get('cov_tol', 1e-3)
    curves, points = [], []
    for c in out['curves']:
        pts = [q for q in c['xyz'] if q is not None and all(math.isfinite(x) for x in q)]
        if not pts:
            continue
        if c['type'] == 'TOUCHING' or diameter(pts) <= case.get('cov_tol', 1e-3):
            points.append([sum(q[i] for q in pts) / len(pts) for i in range(3)])
        else:
            curves.append(pts)
    points += [list(p) for p in out.get('points', [])]
    truth_polys = [b['points'] for b in exp['branches']] + [r['boundary'] for r in exp['coincident_regions']]
    truth_points = [list(p) for p in exp['isolated_points']]
    every = [q for poly in truth_polys + curves for q in poly] + truth_points + points
    span = diameter(every) if every else 1.0
    cell = max(cov * 4, span / 200)
    out_index = Index(curves, points, cell)
    missed = []
    for k, poly in enumerate(truth_polys):
        worst = max(out_index.query(q, cov) for q in sample(poly)) if (curves or points) else math.inf
        if worst > cov:
            missed.append(f'truth branch {k} not covered within {cov:.1e}')
    for k, p in enumerate(truth_points):
        if not (curves or points) or out_index.query(p, cov) > cov:
            missed.append(f'isolated point {k} not found')
    truth_index = Index(truth_polys, truth_points, cell)
    spurious = []
    for k, poly in enumerate(curves):
        worst = max(truth_index.query(q, cov) for q in sample(poly)) if (truth_polys or truth_points) else math.inf
        if worst > cov:
            spurious.append(f'output curve {k} off the truth by more than {cov:.1e}')
    for k, p in enumerate(points):
        if not (truth_polys or truth_points) or truth_index.query(p, cov) > cov:
            spurious.append(f'output point {k} off the truth')
    sig_out = signature(curves, points, join)
    sig_exp = signature(truth_polys, truth_points, join)
    accuracy, unknown = 0.0, False
    for t in case['truth']:
        for poly in curves + [[p] for p in points]:
            for q in sample(poly, 200):
                d = surface_distance(t, q)
                if d is None:
                    unknown = True
                    break
                accuracy = max(accuracy, d)
    rec = lambda name, ok, **f: {'name': name, 'verdict': 'pass' if ok else 'fail', 'units': 'mm',
                                 'method': 'sampled-curve-comparison', 'certified': False, **f}
    checks = [rec('ssi-coverage', not missed, failures=missed[:4], tolerance=cov),
              rec('ssi-spurious', not spurious, failures=spurious[:4], tolerance=cov),
              rec('ssi-topology', sig_out == sig_exp, expected=sig_exp, actual=sig_out)]
    if unknown:
        checks.append({'name': 'ssi-accuracy', 'verdict': 'indeterminate', 'units': 'mm', 'method': 'surface-distance',
                       'certified': False, 'detail': 'a truth surface has no closed-form distance here'})
    else:
        checks.append({'name': 'ssi-accuracy', 'verdict': 'pass' if accuracy <= ACCURACY else 'fail', 'units': 'mm',
                       'method': 'surface-distance', 'certified': False, 'max_distance': accuracy, 'tolerance': ACCURACY})
    return checks
