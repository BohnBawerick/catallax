#!/usr/bin/env python3
"""Generate the capability manifests from dimensions.

    generate.py --out tools/capability/manifests

Every truth below comes from the job's own dimensions: closed forms, exact
boundary integrals of planar regions, or Gauss quadrature of smooth closed-form
integrands. None reads a kernel answer. Variants of a job apply a rigid motion
or a uniform scale to the same construction, and their truths follow the
transformation laws because they are rebuilt from the moved or scaled pieces.
"""
import argparse
import hashlib
import json
import math
import random
import sys
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import scorecard  # noqa: E402
from oracle import checks, solids as so  # noqa: E402

GENERATOR = 'tools/capability/generate.py@1'
LICENCE = 'MIT OR Apache-2.0'
FILE_TOLERANCE = 1e-7  # the STEP writer's default curve tolerance in mm
TURN = {'rotation': ['4', '1', '2', '2'], 'translation': ['25/2', '-7', '3']}
IDENTITY = {'rotation': ['1', '0', '0', '0'], 'translation': ['0', '0', '0']}
PI = math.pi


def s(x):
    """An exact decimal or fraction string."""
    x = F(x)
    return str(x.numerator) if x.denominator == 1 else f'{x.numerator}/{x.denominator}'


def fr(x):
    return F(x) if not isinstance(x, F) else x


def qmul(a, b):
    w1, x1, y1, z1 = map(fr, a)
    w2, x2, y2, z2 = map(fr, b)
    return (w1 * w2 - x1 * x2 - y1 * y2 - z1 * z2, w1 * x2 + x1 * w2 + y1 * z2 - z1 * y2,
            w1 * y2 - x1 * z2 + y1 * w2 + z1 * x2, w1 * z2 + x1 * y2 - y1 * x2 + z1 * w2)


def qrot(q, v):
    w, x, y, z = map(fr, q)
    n = w * w + x * x + y * y + z * z
    m = [[w * w + x * x - y * y - z * z, 2 * (x * y - w * z), 2 * (x * z + w * y)],
         [2 * (x * y + w * z), w * w - x * x + y * y - z * z, 2 * (y * z - w * x)],
         [2 * (x * z - w * y), 2 * (y * z + w * x), w * w - x * x - y * y + z * z]]
    return [sum(m[i][j] * fr(v[j]) for j in range(3)) / n for i in range(3)]


def compose(outer, inner):
    """The pose outer after inner, exactly."""
    inner = inner or IDENTITY
    if outer is None:
        return inner
    rotation = qmul(outer['rotation'], inner['rotation'])
    moved = qrot(outer['rotation'], inner['translation'])
    translation = [moved[i] + fr(outer['translation'][i]) for i in range(3)]
    return {'rotation': [s(v) for v in rotation], 'translation': [s(v) for v in translation]}


def rotate_vector(pose, v):
    return [s(x) for x in qrot(pose['rotation'], v)] if pose else [s(x) for x in v]


class Variant:
    """One rigid placement (and uniform scale) of a family."""

    def __init__(self, name, pose=None, scale=1):
        self.name, self.pose, self.scale = name, pose, F(scale)

    def L(self, x):
        return s(F(x) * self.scale)

    def place(self, pose=None):
        """A stock or sketch pose inside this variant: scale its translation, then apply the variant pose."""
        pose = pose or IDENTITY
        scaled = {'rotation': pose['rotation'], 'translation': [s(F(t) * self.scale) for t in pose['translation']]}
        return compose(self.pose, scaled)

    def motion(self):
        return so.Motion.pose(self.pose) if self.pose else so.Motion()

    def shape(self, base):
        """Wrap a base-frame truth shape spec: scale about the origin, then move."""
        spec = {'scaled': float(self.scale), 'shape': base} if self.scale != 1 else base
        return {'moved': self.pose, 'shape': spec} if self.pose else spec

    def moments(self, base):
        """Base-frame moments scaled and moved by the variant."""
        k = float(self.scale)
        m = so.Moments(base.V * k ** 3, tuple(x * k ** 4 for x in base.S),
                       [[x * k ** 5 for x in row] for row in base.M],
                       None if base.area is None else base.area * k ** 2)
        return m.moved(self.motion())


STANDARD = [Variant('base'), Variant('turned', TURN), Variant('scaled', None, 3)]


def truth_numbers(m):
    p = m.properties()
    out = {'volume': p['volume'], 'centroid': p['centroid'], 'inertia': p['inertia']}
    if 'area' in p:
        out['area'] = p['area']
    return out


def budgets(truth, L, area_bound):
    return checks.budgets(truth, L, area_bound, FILE_TOLERANCE)


def witnesses(shape_spec, box, seed, count=6):
    """Points well inside and well outside the truth, stable under a 2% nudge."""
    shape = so.shape_from_json(shape_spec)
    (x0, y0, z0), (x1, y1, z1) = box
    L = max(x1 - x0, y1 - y0, z1 - z0)
    nudge = 0.02 * L
    rng = random.Random(seed)
    inside, outside = [], []
    for _ in range(4000):
        p = (rng.uniform(x0, x1), rng.uniform(y0, y1), rng.uniform(z0, z1))
        state = shape.contains(p)
        stable = all(shape.contains((p[0] + dx, p[1] + dy, p[2] + dz)) == state
                     for dx, dy, dz in ((nudge, 0, 0), (-nudge, 0, 0), (0, nudge, 0), (0, -nudge, 0), (0, 0, nudge), (0, 0, -nudge)))
        if not stable:
            continue
        bucket = inside if state else outside
        if len(bucket) < count:
            bucket.append([round(v, 9) for v in p])
        if len(inside) >= count and len(outside) >= count:
            break
    return inside + outside


def box_of(points, pad=0.1):
    lo = [min(p[i] for p in points) for i in range(3)]
    hi = [max(p[i] for p in points) for i in range(3)]
    d = max(hi[i] - lo[i] for i in range(3)) * pad
    return [lo[i] - d for i in range(3)], [hi[i] + d for i in range(3)]


def corners(lo, hi):
    return [(a, b, c) for a in (lo[0], hi[0]) for b in (lo[1], hi[1]) for c in (lo[2], hi[2])]


def variant_box(v, lo, hi):
    k = float(v.scale)
    m = v.motion()
    return box_of([m.apply(tuple(x * k for x in p)) for p in corners(lo, hi)], 0.15)


def seed_of(name):
    return int(hashlib.sha256(name.encode()).hexdigest()[:8], 16)


# Truth-shape specs -------------------------------------------------------------------

def seg(a, b):
    return ['seg', [float(x) for x in a], [float(x) for x in b]]


def arc(c, r, a0, sweep):
    return ['arc', [float(x) for x in c], float(r), float(a0), float(sweep)]


def loop(*pieces, sign=1):
    return {'sign': sign, 'pieces': list(pieces)}


def poly(*points):
    pts = [tuple(float(x) for x in p) for p in points]
    return [seg(pts[i], pts[(i + 1) % len(pts)]) for i in range(len(pts))]


def prism_spec(loops, z0, z1, frame=None):
    out = {'prism': {'loops': loops, 'z': [float(z0), float(z1)]}}
    if frame:
        out['prism']['frame'] = frame
    return out


def rev_spec(loops, frame=None):
    out = {'revolution': {'loops': loops}}
    if frame:
        out['revolution']['frame'] = frame
    return out


def csg(op, *parts):
    return {'csg': op, 'parts': list(parts)}


def stock_spec(spec):
    return {'stock': spec}


def frame(origin, z, x):
    return {'origin': [float(v) for v in origin], 'z': [float(v) for v in z], 'x': [float(v) for v in x]}


# Families ------------------------------------------------------------------------------
#
# A family builds one job: for each variant it returns the kernel request, the truth
# moments in the variant frame, the truth shape spec and the derivation text.

def question(name, operands, steps, result, v3=False):
    return {'format': 'exact-brep-question/3' if v3 else 'exact-brep-question/2', 'id': name,
            'operands': operands, 'steps': steps, 'result': result,
            'measure': {'properties': ['volume', 'area', 'centroid', 'inertia'], 'relative': '1e-15', 'absolute': '1e-30'}}


def operand(v, shape, pose=None, **dims):
    out = {'shape': shape}
    for key, value in dims.items():
        out[key] = [v.L(x) for x in value] if isinstance(value, list) else v.L(value)
    out['pose'] = v.place(pose)
    return out


def at(x, y, z):
    return {'rotation': ['1', '0', '0', '0'], 'translation': [s(x), s(y), s(z)]}


def base_stock(shape, pose=None, **dims):
    spec = {'shape': shape, **{k: ([s(x) for x in v] if isinstance(v, list) else s(v)) for k, v in dims.items()}}
    if pose:
        spec['pose'] = pose
    return spec


TOPOLOGY = {
    'block': {'lumps': 1, 'shells': 1, 'faces': 6, 'edges': 12, 'vertices': 8, 'faces_by_kind': {'plane': 6}},
    'cylinder': {'lumps': 1, 'shells': 1, 'faces': 3, 'edges': 2, 'vertices': 0, 'faces_by_kind': {'plane': 2, 'cylinder': 1}},
    'sphere': {'lumps': 1, 'shells': 1, 'faces': 1, 'edges': 0, 'vertices': 0, 'faces_by_kind': {'sphere': 1}},
    'cone': {'lumps': 1, 'shells': 1, 'faces': 3, 'edges': 2, 'vertices': 0, 'faces_by_kind': {'plane': 2, 'cone': 1}},
    'torus': {'lumps': 1, 'shells': 1, 'faces': 1, 'edges': 0, 'vertices': 0, 'faces_by_kind': {'torus': 1}},
}


def s1_family(kind, dims, area, L, lo, hi):
    """One stock primitive; truth from its own closed form."""
    def build(v):
        ops = {'a': operand(v, kind, None, **dims)}
        q = question(f'S1-{kind}-{v.name}', ops, [], 'a')
        base = so.stock(base_stock(kind, **dims))
        m = base.moments().with_area(area)
        return {'request': {'source': 'question', 'problem': q}, 'moments': v.moments(m),
                'shape': v.shape(stock_spec(base_stock(kind, **dims))), 'topology': TOPOLOGY[kind],
                'box': variant_box(v, lo, hi)}
    return build


S1 = [
    ('block', {'size': [12, 7, 5]}, 2 * (12 * 7 + 12 * 5 + 7 * 5), 12, (0, 0, 0), (12, 7, 5)),
    ('cylinder', {'radius': 4, 'height': 9}, 2 * PI * 16 + 2 * PI * 4 * 9, 9, (-4, -4, 0), (4, 4, 9)),
    ('sphere', {'radius': 6}, 4 * PI * 36, 12, (-6, -6, -6), (6, 6, 6)),
    ('cone', {'base_radius': 5, 'top_radius': 2, 'height': 8}, PI * 25 + PI * 4 + PI * 7 * math.sqrt(9 + 64), 10, (-5, -5, 0), (5, 5, 8)),
    ('torus', {'major': 7, 'minor': 2}, 4 * PI * PI * 7 * 2, 18, (-9, -9, -2), (9, 9, 2)),
]


def s2_subtract_through(v):
    ops = {'a': operand(v, 'block', None, size=[10, 10, 10]), 'b': operand(v, 'cylinder', at(5, 5, -1), radius=3, height=12)}
    q = question(f'S2-subtract-through-{v.name}', ops, [{'id': 's1', 'op': 'subtract', 'args': ['a', 'b']}], 's1', v3=True)
    m = (so.block([10, 10, 10]).moments() - so.cylinder(3, 10, so.Motion(None, (5, 5, 0))).moments()).with_area(600 + 42 * PI)
    shape = csg('subtract', stock_spec(base_stock('block', size=[10, 10, 10])), stock_spec(base_stock('cylinder', at(5, 5, -1), radius=3, height=12)))
    topo = {'lumps': 1, 'shells': 1, 'faces': 7, 'edges': 14, 'vertices': 8, 'faces_by_kind': {'plane': 6, 'cylinder': 1}}
    return {'request': {'source': 'question', 'problem': q}, 'moments': v.moments(m), 'shape': v.shape(shape),
            'topology': topo, 'box': variant_box(v, (0, 0, 0), (10, 10, 10)), 'seams': True}


def s2_union_partial(v):
    ops = {'a': operand(v, 'block', None, size=[10, 10, 10]), 'b': operand(v, 'cylinder', at(5, 5, 7), radius=3, height=6)}
    q = question(f'S2-union-partial-{v.name}', ops, [{'id': 's1', 'op': 'unite', 'args': ['a', 'b']}], 's1')
    m = (so.block([10, 10, 10]).moments() + so.cylinder(3, 3, so.Motion(None, (5, 5, 10))).moments()).with_area(600 + 18 * PI)
    shape = csg('union', stock_spec(base_stock('block', size=[10, 10, 10])), stock_spec(base_stock('cylinder', at(5, 5, 7), radius=3, height=6)))
    topo = {'lumps': 1, 'shells': 1, 'faces': 8, 'edges': 14, 'vertices': 8, 'faces_by_kind': {'plane': 7, 'cylinder': 1}}
    return {'request': {'source': 'question', 'problem': q}, 'moments': v.moments(m), 'shape': v.shape(shape),
            'topology': topo, 'box': variant_box(v, (0, 0, 0), (10, 10, 13))}


def s2_intersect_cap(v):
    ops = {'a': operand(v, 'sphere', None, radius=10), 'b': operand(v, 'block', at(-20, -20, 4), size=[40, 40, 20])}
    q = question(f'S2-intersect-cap-{v.name}', ops, [{'id': 's1', 'op': 'intersect', 'args': ['a', 'b']}], 's1')
    t0 = math.acos(0.4)
    region = so.Region([so.Seg((4, 0), (10, 0)), so.Arc((0, 0), 10, 0.0, t0), so.Seg((4, math.sqrt(84)), (4, 0))])
    m = so.revolve(region)
    shape = csg('intersect', stock_spec(base_stock('sphere', radius=10)), stock_spec(base_stock('block', at(-20, -20, 4), size=[40, 40, 20])))
    topo = {'lumps': 1, 'shells': 1, 'faces': 2, 'edges': 1, 'vertices': 0, 'faces_by_kind': {'plane': 1, 'sphere': 1}}
    return {'request': {'source': 'question', 'problem': q}, 'moments': v.moments(m), 'shape': v.shape(shape),
            'topology': topo, 'box': variant_box(v, (-10, -10, 0), (10, 10, 10))}


def s2_disjoint_union(v):
    ops = {'a': operand(v, 'block', None, size=[4, 4, 4]), 'b': operand(v, 'block', at(10, 0, 0), size=[3, 5, 2])}
    q = question(f'S2-disjoint-union-{v.name}', ops, [{'id': 's1', 'op': 'unite', 'args': ['a', 'b']}], 's1')
    m = (so.block([4, 4, 4]).moments() + so.block([3, 5, 2], so.Motion(None, (10, 0, 0))).moments()).with_area(96 + 62)
    shape = csg('union', stock_spec(base_stock('block', size=[4, 4, 4])), stock_spec(base_stock('block', at(10, 0, 0), size=[3, 5, 2])))
    topo = {'lumps': 2, 'shells': 2, 'faces': 12, 'edges': 24, 'vertices': 16, 'faces_by_kind': {'plane': 12}}
    return {'request': {'source': 'question', 'problem': q}, 'moments': v.moments(m), 'shape': v.shape(shape),
            'topology': topo, 'box': variant_box(v, (0, 0, 0), (13, 5, 4)), 'solids': 2}


def s2_shared_face(v):
    ops = {'a': operand(v, 'block', None, size=[6, 4, 3]), 'b': operand(v, 'block', at(6, 0, 0), size=[5, 4, 3])}
    q = question(f'S2-shared-face-{v.name}', ops, [{'id': 's1', 'op': 'unite', 'args': ['a', 'b']}], 's1')
    m = so.block([11, 4, 3]).moments().with_area(2 * (44 + 33 + 12))
    shape = stock_spec(base_stock('block', size=[11, 4, 3]))
    topo = {'lumps': 1, 'shells': 1, 'faces': 6, 'edges': 12, 'vertices': 8, 'faces_by_kind': {'plane': 6}}
    return {'request': {'source': 'question', 'problem': q}, 'moments': v.moments(m), 'shape': v.shape(shape),
            'topology': topo, 'box': variant_box(v, (0, 0, 0), (11, 4, 3))}


def s2_nested_void(v):
    ops = {'a': operand(v, 'block', None, size=[20, 20, 20]), 'b': operand(v, 'sphere', at(10, 10, 10), radius=5)}
    q = question(f'S2-nested-void-{v.name}', ops, [{'id': 's1', 'op': 'subtract', 'args': ['a', 'b']}], 's1')
    m = (so.block([20, 20, 20]).moments() - so.sphere(5, so.Motion(None, (10, 10, 10))).moments()).with_area(2400 + 100 * PI)
    shape = csg('subtract', stock_spec(base_stock('block', size=[20, 20, 20])), stock_spec(base_stock('sphere', at(10, 10, 10), radius=5)))
    topo = {'lumps': 1, 'shells': 2, 'faces': 7, 'faces_by_kind': {'plane': 6, 'sphere': 1}}
    return {'request': {'source': 'question', 'problem': q}, 'moments': v.moments(m), 'shape': v.shape(shape),
            'topology': topo, 'box': variant_box(v, (0, 0, 0), (20, 20, 20)), 'voids': 1}


def s2_steinmetz(v):
    # Two cylinders of radius 5, along x and along y, crossing at the origin.
    along_x = {'rotation': ['1', '0', '1', '0'], 'translation': ['-15', '0', '0']}
    along_y = {'rotation': ['1', '-1', '0', '0'], 'translation': ['0', '-15', '0']}
    ops = {'a': operand(v, 'cylinder', along_x, radius=5, height=30), 'b': operand(v, 'cylinder', along_y, radius=5, height=30)}
    q = question(f'S2-steinmetz-{v.name}', ops, [{'id': 's1', 'op': 'intersect', 'args': ['a', 'b']}], 's1')
    r = 5.0
    # Each z-section is a square of half side sqrt(r^2 - z^2): exact polynomial moments.
    m = so.Moments(16 * r ** 3 / 3, (0.0, 0.0, 0.0),
                   [[64 * r ** 5 / 45, 0, 0], [0, 64 * r ** 5 / 45, 0], [0, 0, 16 * r ** 5 / 15]], 16 * r * r)
    shape = csg('intersect', stock_spec(base_stock('cylinder', along_x, radius=5, height=30)), stock_spec(base_stock('cylinder', along_y, radius=5, height=30)))
    return {'request': {'source': 'question', 'problem': q}, 'moments': v.moments(m), 'shape': v.shape(shape),
            'box': variant_box(v, (-5, -5, -5), (5, 5, 5))}


# Recipes --------------------------------------------------------------------------------

DEEP_BOOLEANS = [('S2-steinmetz', 'S2/intersect/tangent', s2_steinmetz,
                  'bicylinder: square sections of half side sqrt(r^2 - z^2)')]


def recipe(name, steps, result, version=6):
    return {'format': f'catallax-recipe/{version}', 'name': name, 'steps': steps, 'result': result}


def rstock(v, sid, kind, pose=None, **dims):
    out = {'id': sid, 'op': kind}
    for key, value in dims.items():
        out[key] = [v.L(x) for x in value] if isinstance(value, list) else v.L(value)
    out['pose'] = v.place(pose)
    return out


def sketch(v, sid, loops, plane=None):
    def pt(p):
        return [v.L(p[0]), v.L(p[1])]
    out = []
    for lp in loops:
        segs = []
        for item in lp:
            item = dict(item)
            for key in ('to', 'centre'):
                if key in item:
                    item[key] = pt(item[key])
            if 'radius' in item:
                item['radius'] = v.L(item['radius'])
            if 'axis' in item:
                item['axis'] = pt(item['axis'])
            segs.append(item)
        out.append(segs)
    return {'id': sid, 'op': 'sketch', 'plane': v.place(plane), 'loops': out}


def rect_loop(x0, y0, w, h):
    return [{'kind': 'line', 'id': 'a', 'to': [x0 + w, y0]}, {'kind': 'line', 'id': 'b', 'to': [x0 + w, y0 + h]},
            {'kind': 'line', 'id': 'c', 'to': [x0, y0 + h]}, {'kind': 'line', 'id': 'd', 'to': [x0, y0]}]


def side(step, segment):
    return {'step': step, 'role': {'side': {'segment': segment}}}


def edge(a, b):
    return {'between': [a, b]}


def recipe_variant(v, steps, result, base_moments, base_shape, lo, hi, name, **extra):
    out = {'request': {'source': 'recipe', 'problem': recipe(name, steps, result)}, 'moments': v.moments(base_moments),
           'shape': v.shape(base_shape), 'box': variant_box(v, lo, hi)}
    out.update(extra)
    return out


Y_ALONG = frame((0, 0, 0), (0, -1, 0), (1, 0, 0))   # local (x, y, z) = world (x, z, -y)
X_ALONG = frame((0, 0, 0), (1, 0, 0), (0, 1, 0))    # local (x, y, z) = world (y, z, x)


def section_prism(loops, z0, z1, along):
    spec = prism_spec(loops, z0, z1, along)
    return so.shape_from_json(spec).moments(), spec


def f1_polygon(v):
    pts = [(0, 0), (10, 0), (10, 4), (4, 4), (4, 10), (0, 10)]
    lp = [{'kind': 'line', 'id': f'l{i}', 'to': list(p)} for i, p in enumerate(pts[1:] + pts[:1])]
    steps = [sketch(v, 's', [lp]), {'id': 'e', 'op': 'extrude', 'profile': 's', 'distance': v.L(7)}]
    spec = prism_spec([loop(*poly(*pts))], 0, 7)
    return recipe_variant(v, steps, 'e', so.shape_from_json(spec).moments(), spec, (0, 0, 0), (10, 10, 7), f'F1-polygon-{v.name}')


def f1_holed(v):
    plane = {'rotation': ['3', '1', '1', '1'], 'translation': ['1', '2', '3']}
    steps = [sketch(v, 's', [rect_loop(0, 0, 10, 8), [{'kind': 'circle', 'id': 'h', 'centre': [5, 4], 'radius': 2}]], plane),
             {'id': 'e', 'op': 'extrude', 'profile': 's', 'distance': v.L(-6)}]
    inner = prism_spec([loop(*poly((0, 0), (10, 0), (10, 8), (0, 8))), loop(['circle', [5.0, 4.0], 2.0], sign=-1)], -6, 0)
    spec = {'moved': plane, 'shape': inner}
    m = so.shape_from_json(inner).moments().moved(so.Motion.pose(plane))
    lo, hi = box_of([so.Motion.pose(plane).apply(p) for p in corners((0, 0, -6), (10, 8, 0))], 0.0)
    return recipe_variant(v, steps, 'e', m, spec, lo, hi, f'F1-holed-{v.name}')


def f1_arc(v):
    lp = [{'kind': 'line', 'id': 'a', 'to': [10, 0]}, {'kind': 'arc', 'id': 'b', 'centre': [10, 5], 'to': [10, 10], 'turn': 'ccw'},
          {'kind': 'line', 'id': 'c', 'to': [0, 10]}, {'kind': 'line', 'id': 'd', 'to': [0, 0]}]
    steps = [sketch(v, 's', [lp]), {'id': 'e', 'op': 'extrude', 'profile': 's', 'distance': v.L(4)}]
    spec = prism_spec([loop(seg((0, 0), (10, 0)), arc((10, 5), 5, -PI / 2, PI), seg((10, 10), (0, 10)), seg((0, 10), (0, 0)))], 0, 4)
    return recipe_variant(v, steps, 'e', so.shape_from_json(spec).moments(), spec, (0, 0, 0), (15, 10, 4), f'F1-arc-{v.name}')


def f1_ellipse(v):
    steps = [sketch(v, 's', [[{'kind': 'ellipse', 'id': 'el', 'centre': [0, 0], 'axis': [6, 0], 'ratio': '1/2'}]]),
             {'id': 'e', 'op': 'extrude', 'profile': 's', 'distance': v.L(5)}]
    spec = prism_spec([loop(['ellipse', [0.0, 0.0], [6.0, 0.0], 0.5])], 0, 5)
    m = so.shape_from_json(spec).moments()
    # The ellipse perimeter is not elementary; integrate it once with the region's own quadrature.
    return recipe_variant(v, steps, 'e', m, spec, (-6, -3, 0), (6, 3, 5), f'F1-ellipse-{v.name}')


def f1_through(v):
    steps = [rstock(v, 'b', 'block', None, size=[20, 20, 10]),
             sketch(v, 's', [[{'kind': 'circle', 'id': 'h', 'centre': [10, 10], 'radius': 3}]], at(0, 0, 5)),
             {'id': 'cut', 'op': 'extrude_through', 'target': 'b', 'profile': 's'}]
    m = (so.block([20, 20, 10]).moments() - so.cylinder(3, 10, so.Motion(None, (10, 10, 0))).moments()).with_area(1600 + 42 * PI)
    spec = csg('subtract', stock_spec(base_stock('block', size=[20, 20, 10])), stock_spec(base_stock('cylinder', at(10, 10, -5), radius=3, height=20)))
    return recipe_variant(v, steps, 'cut', m, spec, (0, 0, 0), (20, 20, 10), f'F1-through-{v.name}')


# Rounds, chamfers and shells: P2 operations with independently derived truth ----------------

def e1_convex(v):
    steps = [rstock(v, 'b', 'block', None, size=[20, 20, 10]),
             {'id': 'r', 'op': 'fillet', 'body': 'b', 'radius': v.L(2), 'edges': [edge({'step': 'b', 'role': 'end'}, side('b', 'x_max'))]}]
    m, spec = section_prism([loop(seg((0, 0), (20, 0)), seg((20, 0), (20, 8)), arc((18, 8), 2, 0, PI / 2), seg((18, 10), (0, 10)), seg((0, 10), (0, 0)))], -20, 0, Y_ALONG)
    return recipe_variant(v, steps, 'r', m, spec, (0, 0, 0), (20, 20, 10), f'E1-convex-{v.name}')


def e1_concave(v):
    steps = [rstock(v, 'a', 'block', None, size=[20, 20, 5]), rstock(v, 'c', 'block', None, size=[20, 5, 15]),
             {'id': 'u', 'op': 'boolean', 'kind': 'union', 'target': 'a', 'tool': 'c'},
             {'id': 'r', 'op': 'fillet', 'body': 'u', 'radius': v.L(2), 'edges': [edge({'step': 'a', 'role': 'end'}, side('c', 'y_max'))]}]
    m, spec = section_prism([loop(seg((0, 0), (20, 0)), seg((20, 0), (20, 5)), seg((20, 5), (7, 5)), arc((7, 7), 2, -PI / 2, -PI / 2),
                                  seg((5, 7), (5, 15)), seg((5, 15), (0, 15)), seg((0, 15), (0, 0)))], 0, 20, X_ALONG)
    return recipe_variant(v, steps, 'r', m, spec, (0, 0, 0), (20, 20, 15), f'E1-concave-{v.name}')


def e1_rim(v):
    steps = [rstock(v, 'c', 'cylinder', None, radius=10, height=8),
             {'id': 'r', 'op': 'fillet', 'body': 'c', 'radius': v.L(2), 'edges': [edge({'step': 'c', 'role': 'end'}, side('c', 'wall'))]}]
    spec = rev_spec([loop(seg((0, 0), (8, 0)), seg((8, 0), (8, 8)), arc((6, 8), 2, 0, PI / 2), seg((6, 10), (0, 10)), seg((0, 10), (0, 0)))])
    return recipe_variant(v, steps, 'r', so.shape_from_json(spec).moments(), spec, (-10, -10, 0), (10, 10, 8), f'E1-rim-{v.name}')


def rounded_rect_loop():
    return [{'kind': 'line', 'id': 'l1', 'to': [16, 0]}, {'kind': 'arc', 'id': 'a1', 'centre': [16, 4], 'to': [20, 4], 'turn': 'ccw'},
            {'kind': 'line', 'id': 'l2', 'to': [20, 12]}, {'kind': 'arc', 'id': 'a2', 'centre': [16, 12], 'to': [16, 16], 'turn': 'ccw'},
            {'kind': 'line', 'id': 'l3', 'to': [4, 16]}, {'kind': 'arc', 'id': 'a3', 'centre': [4, 12], 'to': [0, 12], 'turn': 'ccw'},
            {'kind': 'line', 'id': 'l4', 'to': [0, 4]}, {'kind': 'arc', 'id': 'a4', 'centre': [4, 4], 'to': [4, 0], 'turn': 'ccw'}]


def rounded_rect_pieces(inset=0):
    r = 4 - inset
    a, b = inset, inset
    return [seg((4, a), (16, a)), arc((16, 4), r, -PI / 2, PI / 2), seg((20 - inset, 4), (20 - inset, 12)), arc((16, 12), r, 0, PI / 2),
            seg((16, 16 - inset), (4, 16 - inset)), arc((4, 12), r, PI / 2, PI / 2), seg((b, 12), (b, 4)), arc((4, 4), r, PI, PI / 2)]


def e1_chain(v):
    lp = rounded_rect_loop()
    steps = [sketch(v, 's', [lp]), {'id': 'e', 'op': 'extrude', 'profile': 's', 'distance': v.L(6)},
             {'id': 'r', 'op': 'fillet', 'body': 'e', 'radius': v.L(1),
              'edges': [edge({'step': 'e', 'role': 'end'}, side('e', item['id'])) for item in lp]}]
    body = prism_spec([loop(*rounded_rect_pieces())], 0, 6)
    # The removed rim: a unit spandrel swept along each straight side and turned about each corner centre.
    spandrel = [loop(seg((0, 0), (0, 1)), seg((0, 1), (1, 1)), arc((1, 0), 1, PI / 2, PI / 2))]
    pieces = []
    for origin, z, x in (((4, 0, 5), (1, 0, 0), (0, 1, 0)), ((20, 4, 5), (0, 1, 0), (-1, 0, 0)),
                         ((16, 16, 5), (-1, 0, 0), (0, -1, 0)), ((0, 12, 5), (0, -1, 0), (1, 0, 0))):
        pieces.append(prism_spec(spandrel, 0, 12 if z[0] else 8, frame(origin, z, x)))
    # In (axial, radial) about a corner centre: the square a 5..6, r 3..4 less the disc about (5, 3).
    corner = [loop(seg((6, 3), (6, 4)), seg((6, 4), (5, 4)), arc((5, 3), 1, PI / 2, -PI / 2))]
    for (cx, cy), phi in (((16, 4), -PI / 2), ((16, 12), 0.0), ((4, 12), PI / 2), ((4, 4), PI)):
        pieces.append({'sector': {'loops': corner, 'phi': [phi, phi + PI / 2], 'frame': frame((cx, cy, 0), (0, 0, 1), (1, 0, 0))}})
    spec = csg('subtract', body, *pieces)
    m = so.shape_from_json(body).moments()
    for piece in pieces:
        m = m - so.shape_from_json(piece).moments()
    area = 256 + 16 * PI + 216 + 9 * PI + 5 * (40 + 8 * PI) + 20 * PI + 3 * PI * PI + 2 * PI
    return recipe_variant(v, steps, 'r', m.with_area(area), spec, (0, 0, 0), (20, 16, 6), f'E1-chain-{v.name}')


def e4_equal(v):
    steps = [rstock(v, 'b', 'block', None, size=[20, 20, 10]),
             {'id': 'c', 'op': 'chamfer', 'body': 'b', 'distance': v.L(2), 'edges': [edge({'step': 'b', 'role': 'end'}, side('b', 'x_max'))]}]
    m, spec = section_prism([loop(*poly((0, 0), (20, 0), (20, 8), (18, 10), (0, 10)))], -20, 0, Y_ALONG)
    return recipe_variant(v, steps, 'c', m, spec, (0, 0, 0), (20, 20, 10), f'E4-equal-{v.name}')


def e4_unequal(v):
    # RECIPE 4.6: the first distance lies on the face of the first pattern, here the end face.
    steps = [rstock(v, 'b', 'block', None, size=[20, 20, 10]),
             {'id': 'c', 'op': 'chamfer', 'body': 'b', 'distance': v.L(2), 'other_distance': v.L(3),
              'edges': [edge({'step': 'b', 'role': 'end'}, side('b', 'x_max'))]}]
    m, spec = section_prism([loop(*poly((0, 0), (20, 0), (20, 7), (18, 10), (0, 10)))], -20, 0, Y_ALONG)
    return recipe_variant(v, steps, 'c', m, spec, (0, 0, 0), (20, 20, 10), f'E4-unequal-{v.name}')


def e4_rim(v):
    steps = [rstock(v, 'c', 'cylinder', None, radius=10, height=8),
             {'id': 'k', 'op': 'chamfer', 'body': 'c', 'distance': v.L(2), 'edges': [edge({'step': 'c', 'role': 'end'}, side('c', 'wall'))]}]
    spec = rev_spec([loop(*poly((0, 0), (8, 0), (8, 8), (6, 10), (0, 10)))])
    return recipe_variant(v, steps, 'k', so.shape_from_json(spec).moments(), spec, (-10, -10, 0), (10, 10, 8), f'E4-rim-{v.name}')


def e4_hole(v):
    steps = [rstock(v, 'b', 'block', None, size=[20, 20, 10]), rstock(v, 'h', 'cylinder', at(10, 10, -1), radius=4, height=12),
             {'id': 'cut', 'op': 'boolean', 'kind': 'subtract', 'target': 'b', 'tool': 'h'},
             {'id': 'k', 'op': 'chamfer', 'body': 'cut', 'distance': v.L(1), 'edges': [edge({'step': 'b', 'role': 'end'}, side('h', 'wall'))]}]
    tool = rev_spec([loop(*poly((-1, 0), (11, 0), (11, 6), (10, 5), (9, 4), (-1, 4)))], frame((10, 10, 0), (0, 0, 1), (1, 0, 0)))
    removed = rev_spec([loop(*poly((0, 0), (10, 0), (10, 5), (9, 4), (0, 4)))], frame((10, 10, 0), (0, 0, 1), (1, 0, 0)))
    spec = csg('subtract', stock_spec(base_stock('block', size=[20, 20, 10])), tool)
    m = (so.block([20, 20, 10]).moments() - so.shape_from_json(removed).moments()).with_area(1600 + 31 * PI + 9 * math.sqrt(2) * PI)
    return recipe_variant(v, steps, 'k', m, spec, (0, 0, 0), (20, 20, 10), f'E4-hole-{v.name}')


def e5(v, name, open_faces, inner_pos, inner_size, cut_pos, cut_size, area):
    steps = [rstock(v, 'b', 'block', None, size=[40, 30, 12]),
             {'id': 'sh', 'op': 'shell', 'body': 'b', 'open': [{'face': f} for f in open_faces], 'thickness': v.L(2)}]
    m = (so.block([40, 30, 12]).moments() - so.block(inner_size, so.Motion(None, inner_pos)).moments()).with_area(area)
    spec = csg('subtract', stock_spec(base_stock('block', size=[40, 30, 12])), stock_spec(base_stock('block', at(*cut_pos), size=cut_size)))
    return recipe_variant(v, steps, 'sh', m, spec, (0, 0, 0), (40, 30, 12), f'E5-{name}-{v.name}', **({'voids': 1} if not open_faces else {}))


def e5_top(v):
    return e5(v, 'top', [{'step': 'b', 'role': 'end'}], (2, 2, 2), [36, 26, 10], (2, 2, 2), [36, 26, 14], 5320)


def e5_two(v):
    return e5(v, 'two', [{'step': 'b', 'role': 'end'}, side('b', 'y_min')], (2, 0, 2), [36, 28, 10], (2, -2, 2), [36, 30, 14], 4640)


def e5_closed(v):
    return e5(v, 'closed', [], (2, 2, 2), [36, 26, 8], (2, 2, 2), [36, 26, 8], 6944)


def e5_cylinder(v):
    steps = [rstock(v, 'c', 'cylinder', None, radius=10, height=12),
             {'id': 'sh', 'op': 'shell', 'body': 'c', 'open': [{'face': {'step': 'c', 'role': 'end'}}], 'thickness': v.L(2)}]
    spec = rev_spec([loop(*poly((0, 0), (2, 0), (2, 8), (12, 8), (12, 10), (0, 10)))])
    return recipe_variant(v, steps, 'sh', so.shape_from_json(spec).moments(), spec, (-10, -10, 0), (10, 10, 12), f'E5-cylinder-{v.name}')


# Curved extents and tapers ---------------------------------------------------------------

def rect_sketch(v, x0, y0, w, h):
    return sketch(v, 's', [rect_loop(x0, y0, w, h)])


def f4(v, name, target_step, op, rect, surface, lo, hi, limit=True):
    x0, y0, w, h = rect
    step = {'id': 'e', 'op': op, 'target': target_step['id'], 'profile': 's'}
    if limit:
        step['limit'] = {'face': limit}
    steps = [target_step, rect_sketch(v, x0, y0, w, h), step]
    spec = {'heightfield': {'rect': [x0, y0, x0 + w, y0 + h], 'surface': surface}}
    return recipe_variant(v, steps, 'e', so.shape_from_json(spec).moments(), spec, lo, hi, f'F4-{name}-{v.name}')


def f4_sphere(v):
    return f4(v, 'sphere', rstock(v, 't', 'sphere', at(0, 0, 30), radius=20), 'extrude_to', (-3, -2, 6, 4),
              {'kind': 'sphere-below', 'centre': [0, 0, 30], 'radius': 20}, (-3, -2, 0), (3, 2, 11), side('t', 'wall'))


def f4_cylinder(v):
    pose = {'rotation': ['1', '0', '1', '0'], 'translation': ['-20', '0', '30']}
    return f4(v, 'cylinder', rstock(v, 't', 'cylinder', pose, radius=15, height=40), 'extrude_to', (-3, -2, 6, 4),
              {'kind': 'cylinder-x-below', 'y': 0, 'z': 30, 'radius': 15}, (-3, -2, 0), (3, 2, 16), side('t', 'wall'))


def f4_cone(v):
    return f4(v, 'cone', rstock(v, 't', 'cone', at(0, 0, 20), base_radius=2, top_radius=22, height=20), 'extrude_to', (7, -2, 6, 4),
              {'kind': 'cone-wall', 'offset': 18, 'slope': 1}, (7, -2, 0), (13, 2, 32), side('t', 'wall'))


def f4_plane(v):
    return f4(v, 'plane', rstock(v, 't', 'block', at(-10, -10, 15), size=[20, 20, 10]), 'extrude_to', (-3, -2, 6, 4),
              {'kind': 'constant', 'z': 15}, (-3, -2, 0), (3, 2, 15), {'step': 't', 'role': 'start'})


def f4_next(v):
    return f4(v, 'next-sphere', rstock(v, 't', 'sphere', at(0, 0, 30), radius=20), 'extrude_next', (2, -2, 6, 4),
              {'kind': 'sphere-below', 'centre': [0, 0, 30], 'radius': 20}, (2, -2, 0), (8, 2, 12), limit=None)


def f4_torus(v):
    steps = [rstock(v, 't', 'torus', at(0, 0, 30), major=20, minor=5),
             sketch(v, 's', [[{'kind': 'circle', 'id': 'o', 'centre': [0, 0], 'radius': 23}], [{'kind': 'circle', 'id': 'i', 'centre': [0, 0], 'radius': 17}]]),
             {'id': 'e', 'op': 'extrude_to', 'target': 't', 'profile': 's', 'limit': {'face': side('t', 'wall')}}]
    t1 = math.atan2(3, -4)
    spec = rev_spec([loop(seg((0, 17), (0, 23)), seg((0, 23), (26, 23)), arc((30, 20), 5, t1, 2 * (PI - t1)), seg((26, 17), (0, 17)))])
    return recipe_variant(v, steps, 'e', so.shape_from_json(spec).moments(), spec, (-23, -23, 0), (23, 23, 26), f'F4-torus-{v.name}')


def f5(v, name, degrees):
    steps = [rect_sketch(v, 0, 0, 10, 8), {'id': 'e', 'op': 'extrude_tapered', 'profile': 's', 'distance': v.L(4), 'angle': str(degrees)}]
    spec = {'taper': {'box': [5, 4, 10, 8, 4, degrees]}}
    grow = max(0.0, -4 * math.tan(math.radians(degrees)))
    return recipe_variant(v, steps, 'e', so.shape_from_json(spec).moments(), spec, (-grow, -grow, 0), (10 + grow, 8 + grow, 4), f'F5-{name}-{v.name}')


def f5_positive(v):
    return f5(v, 'positive', 10)


def f5_negative(v):
    return f5(v, 'negative', -10)


# Imported STEP files: the step-conformance generated parts (CC0) ---------------------------

CONFORMANCE = 'data/step-conformance'


def import_family(name, truth_file):
    def build(v):
        path = HERE / CONFORMANCE / f'{name}.step'
        data = path.read_bytes()
        digest = hashlib.sha256(data).hexdigest()
        truth = json.loads((HERE / CONFORMANCE / f'{name}.truth.json').read_text())
        specs = [so.revolved_profile(solid) for solid in truth['solids']]
        m = None
        for spec in specs:
            piece = so.shape_from_json(spec).moments()
            m = piece if m is None else m + piece
        if len(specs) == 1:
            m = m.with_area(so.shape_from_json(specs[0]).moments().area)
        shape = specs[0] if len(specs) == 1 else csg('union', *specs)
        pts = []
        for spec in specs:
            r = max(max(abs(x) for x in p[1] + p[2]) if p[0] == 'seg' else abs(p[1][0]) + p[2] + abs(p[1][1])
                    for p in spec['revolution']['loops'][0]['pieces'])
            o = spec['revolution']['frame']['origin']
            pts += [(o[0] - r, o[1] - r, o[2] - r), (o[0] + r, o[1] + r, o[2] + r)]
        lo, hi = box_of(pts, 0.0)
        request = {'source': 'recipe', 'problem': {'format': 'catallax-import-recipe/1',
                   'recipe': recipe(f'X2-{name}', [{'id': 'imp', 'op': 'import_step', 'file': {'name': f'{name}.step', 'sha256': digest},
                                                    'pose': v.place(None), 'decisions': {}}], 'imp'),
                   'files': {digest: {'path': f'{CONFORMANCE}/{name}.step'}}}}
        return {'request': request, 'moments': v.moments(m), 'shape': v.shape(shape), 'box': variant_box(v, lo, hi),
                'solids': len(specs), 'reimport': True}
    return build


# SSI corpus pairs (MIT OR Apache-2.0), vendored and thinned --------------------------------

SSI_POSES = ('as-given', 'moved', 'turned', 'scaled')


# Cases whose nominal truth the written input contradicts, with no proof in the oracle that
# settles them. Their checks are indeterminate, so the jobs stay unjudged.
DISPUTED_SSI = {
    'y23_t6_ex4_tangential_point': 'the written decimals separate the two patches by about 5.9e-17 next to the '
                                   'stated tangential point (docs/evidence/p2-ssi-corpus.md), so the nominal point '
                                   'is not a common point of the written input',
}


def ssi_family(case_id, pinned=None):
    """A vendored, thinned case, or with pinned set, a case read from the fetched corpus checkout."""
    def build(v):
        if pinned:
            request = {'adapter': 'ssi', 'case': f'ssi-corpus:cases/data/{case_id}.json', 'case_sha256': pinned,
                       'pose': v.name}
        else:
            request = {'adapter': 'ssi', 'case': f'data/ssi/{case_id}.json', 'pose': v.name}
        if case_id in DISPUTED_SSI:
            request['dispute'] = DISPUTED_SSI[case_id]
        return {'request': request}
    return build


SSI_INDEX = 'data/ssi-corpus-index.json'
SSI_CLASSES = {'1 transversal': 'transversal', '2 tangent curve': 'tangent-curve', '3 isolated point': 'isolated-point',
               '4 singular': 'singular', '5 boundary': 'boundary', '6 coincident': 'coincident',
               '7 near-degenerate': 'near-degenerate', '8 periodic/seam/pole': 'seam-pole',
               '9 high degree/rational': 'high-degree', 'Y23 published parameters': 'published',
               'Y23 reconstruction': 'reconstruction'}


def ssi_cell(case):
    """The register cell of a corpus case, from its class and how many of its two surfaces are splines."""
    difficulty = SSI_CLASSES[case['class']]
    splines = sum(s.get('type') == 'nurbs' for s in case['surfaces'])
    family = ('analytic', 'spline-analytic', 'spline-spline')[splines]
    if difficulty in ('tangent-curve', 'isolated-point', 'near-degenerate'):
        return f'I4/ssi/{difficulty}/{family}'
    return f"{('I1', 'I2', 'I3')[splines]}/ssi/{difficulty}"


def index_ssi(source):
    cases = {}
    for path in sorted((source / 'cases' / 'data').glob('*.json')):
        case = json.loads(path.read_text())
        cases[path.stem] = {'sha256': hashlib.sha256(path.read_bytes()).hexdigest(), 'cell': ssi_cell(case)}
    index = {'url': SSI_PROVENANCE['url'], 'commit': SSI_PROVENANCE['commit'], 'cases': cases}
    (HERE / SSI_INDEX).write_text(json.dumps(index, indent=1, sort_keys=True) + '\n')


# Jobs -------------------------------------------------------------------------------------

def job(name, line, cell, build, variants=None, kind='geometry', checks=None, truth_method='closed-form',
        derivation='', provenance=None, stages=None, budget=None, view=None):
    variants = variants or STANDARD
    out_variants = []
    for v in variants:
        built = build(v)
        entry = {'name': v.name, 'request': built['request']}
        if 'moments' in built:
            numbers = truth_numbers(built['moments'])
            L = max(hi - lo for lo, hi in zip(*built['box'])) / 1.3
            entry['truth'] = {'properties': numbers, 'shape': built['shape'], 'scale_mm': L,
                              'witnesses': witnesses(built['shape'], built['box'], seed_of(name + v.name)),
                              'structure': {'solids': built.get('solids', 1), 'voids': built.get('voids', 0),
                                            'max_uncertainty_mm': 1e-6, 'seams_required': bool(built.get('seams'))}}
            if 'topology' in built:
                entry['truth']['topology'] = built['topology']
            entry['budgets'] = budgets(numbers, L, 6 * L * L)
            if built.get('reimport'):
                entry['reimport'] = True
        out_variants.append(entry)
    if checks is None:
        checks = []
        if any('topology' in v.get('truth', {}) for v in out_variants):
            checks.append({'name': 'kernel-topology', 'units': 'count', 'stage': 'build'})
        if out_variants[0]['request'].get('source') == 'question':
            checks.append({'name': 'kernel-properties', 'units': 'mm', 'stage': 'build'})
        checks += [{'name': n, 'units': u, 'stage': 'build'} for n, u in (
            ('step-structure', 'count'), ('step-mass', 'mm'), ('step-closure', 'mm'),
            ('step-orientation', 'mm'), ('step-containment', 'mm'))]
    out = {'id': name, 'line': line, 'cell': cell, 'view': view or ('exchange' if line.startswith('X') else 'kernel'),
           'intent': 'positive', 'kind': kind, 'variants': out_variants, 'checks': checks,
           'truth': {'method': truth_method, 'derivation': derivation, 'independent_of': 'Catallax'},
           'budget': budget or {'max_work': 100_000_000, 'deadline_s': 30},
           'provenance': provenance or {'source': 'generated', 'generator': GENERATOR, 'licence': LICENCE}}
    if stages:
        out['stages'] = stages
    return out


EXCHANGE_STAGES = ['admission', 'export', 'fidelity', 'self-reread']
CONFORMANCE_PROVENANCE = {'source': 'step-conformance', 'url': 'https://github.com/dan335/step-conformance',
                          'commit': '96f30bbe09549ef37dbd0a956d70bd8a183fd5d2', 'licence': 'CC0-1.0',
                          'modifications': 'none; files copied byte for byte'}
SSI_PROVENANCE = {'source': 'ssi-corpus', 'url': 'https://github.com/jyviko/ssi-corpus',
                  'commit': 'b04c8a6093a8b3505d865d1dd874ec3879ccb1f9', 'licence': 'MIT OR Apache-2.0',
                  'modifications': 'expected branches thinned to at most 1001 points'}
FAST_IMPORTS = ['cylinder', 'cylinder_inch', 'cylinder_placed', 'cylinder_seam', 'cylinder_twice', 'cone_point',
                'cone_point_vertex', 'dome', 'far_cylinder', 'tiny_pin', 'torus_ring', 'washer']
DEEP_IMPORTS = ['sheet_disc', 'cylinder_nurbs', 'dome_nurbs', 'torus_ring_nurbs']
FAST_SSI = [('c1_plane_cyl_ellipse', 'I1/ssi/transversal'), ('c1_torus_plane_nested', 'I1/ssi/transversal'),
            ('c1_cyl_cyl_two_loops', 'I1/ssi/transversal'), ('c4_steinmetz', 'I1/ssi/singular'),
            ('c5_cyl_end_circle', 'I1/ssi/boundary'), ('c6_cyl_overlap', 'I1/ssi/coincident'),
            ('c8_sphere_plane_poles', 'I1/ssi/seam-pole'), ('c1n_parab_plane_circle', 'I2/ssi/transversal'),
            ('c2_sphere_in_cyl', 'I4/ssi/tangent-curve/analytic'), ('c3_spheres_external', 'I4/ssi/isolated-point/analytic'),
            ('c7_tiny_loop_sphere_1e-6', 'I4/ssi/near-degenerate/analytic'), ('c2n_parabcyl_plane', 'I4/ssi/tangent-curve/spline-analytic')]


# Deep-only jobs get a deadline the 100M work allowance reaches first on a GitHub-hosted runner,
# so a limit verdict does not depend on the host's speed.
DEEP_BUDGET = {'max_work': 100_000_000, 'deadline_s': 120}


def ssi_job(case_id, cell, pinned=None):
    provenance = SSI_PROVENANCE if not pinned else dict(SSI_PROVENANCE, modifications='none; fetched at the pinned commit')
    return job(f'SSI-{case_id}', cell.split('/')[0], cell, ssi_family(case_id, pinned), [Variant(p) for p in SSI_POSES],
               budget=DEEP_BUDGET if pinned else None,
               kind='ssi', truth_method='corpus-truth', derivation='closed-form truth curves shipped with the corpus',
               provenance=provenance,
               checks=[{'name': n, 'units': 'mm', 'stage': 'build'} for n in ('ssi-coverage', 'ssi-spurious', 'ssi-topology', 'ssi-accuracy')])


def import_job(name, cell):
    return job(f'X2-{name}', 'X2', cell, import_family(name, name), [Variant('base')], kind='import',
               truth_method='corpus-truth', derivation='revolved profile truth shipped with the generated part',
               provenance=CONFORMANCE_PROVENANCE, stages=EXCHANGE_STAGES,
               checks=[{'name': 'step-structure', 'units': 'count', 'stage': 'export'},
                       {'name': 'step-mass', 'units': 'mm', 'stage': 'fidelity'},
                       {'name': 'step-orientation', 'units': 'mm', 'stage': 'fidelity'},
                       {'name': 'step-containment', 'units': 'mm', 'stage': 'fidelity'},
                       {'name': 'self-reread', 'units': 'count', 'stage': 'self-reread'}])


IMPORT_CELLS = {'cylinder': 'X2/import/analytic', 'cylinder_inch': 'X2/import/units', 'cylinder_placed': 'X2/import/assembly',
                'cylinder_seam': 'X2/import/analytic', 'cylinder_twice': 'X2/import/assembly', 'cone_point': 'X2/import/apex',
                'cone_point_vertex': 'X2/import/apex', 'dome': 'X2/import/analytic', 'far_cylinder': 'X2/import/placement',
                'tiny_pin': 'X2/import/scale', 'torus_ring': 'X2/import/analytic', 'washer': 'X2/import/analytic',
                'sheet_disc': 'X2/import/scale', 'cylinder_nurbs': 'X2/import/spline', 'dome_nurbs': 'X2/import/spline',
                'torus_ring_nurbs': 'X2/import/spline'}


def fast_jobs():
    jobs = []
    for kind, dims, area, L, lo, hi in S1:
        jobs.append(job(f'S1-{kind}', 'S1', f'S1/construct/{kind}/ordinary', s1_family(kind, dims, area, L, lo, hi),
                        derivation=f'closed-form {kind} volume, area, centroid and inertia'))
    for name, cell, fn, note in (
            ('S2-subtract-through', 'S2/subtract/partial', s2_subtract_through, 'block less the coaxial cylinder inside it'),
            ('S2-union-partial', 'S2/unite/partial', s2_union_partial, 'block plus the cylinder above its top face'),
            ('S2-intersect-cap', 'S2/intersect/partial', s2_intersect_cap, 'spherical cap of height 6 as a revolved region'),
            ('S2-disjoint-union', 'S2/unite/disjoint', s2_disjoint_union, 'sum of two separate blocks'),
            ('S2-nested-void', 'S2/subtract/nested', s2_nested_void, 'block less the sphere inside it'),
            ('S2-shared-face', 'S2/unite/face-sharing', s2_shared_face, 'two blocks sharing a face make one block')):
        jobs.append(job(name, 'S2', cell, fn, derivation=note))
    for name, cell, fn, note in (
            ('F1-polygon', 'F1/blind/polygon', f1_polygon, 'prism of the L hexagon'),
            ('F1-holed', 'F1/blind/polygon-holed', f1_holed, 'prism of a rectangle less a disc, in a tilted plane, extruded backwards'),
            ('F1-arc', 'F1/blind/arc', f1_arc, 'prism of a rectangle with a half disc'),
            ('F1-ellipse', 'F1/blind/ellipse', f1_ellipse, 'elliptic prism'),
            ('F1-through', 'F1/through-all/arc', f1_through, 'block less the cylinder through it')):
        jobs.append(job(name, 'F1', cell, fn, derivation=note))
    for name, cell, fn, note in (
            ('E1-convex', 'E1/round/convex-edge', e1_convex, 'prism of the rounded section'),
            ('E1-concave', 'E1/round/concave-edge', e1_concave, 'prism of the L section with the concave round'),
            ('E1-rim', 'E1/round/closed-rim', e1_rim, 'revolved section with the rim round'),
            ('E1-chain', 'E1/round/tangent-chain', e1_chain, 'rounded prism less spandrel prisms and corner sectors'),
            ('E4-equal', 'E4/chamfer/equal', e4_equal, 'prism of the bevelled section'),
            ('E4-unequal', 'E4/chamfer/unequal', e4_unequal, 'prism of the bevelled section, 2 mm on the end face and 3 mm on the side'),
            ('E4-rim', 'E4/chamfer/rim', e4_rim, 'revolved bevelled section'),
            ('E4-hole', 'E4/chamfer/hole', e4_hole, 'block less the revolved hole and countersink'),
            ('E5-top', 'E5/shell/one-face', e5_top, 'block less the cavity open at the top'),
            ('E5-two', 'E5/shell/two-faces', e5_two, 'block less the cavity open at the top and one side'),
            ('E5-cylinder', 'E5/shell/curved-wall', e5_cylinder, 'revolved cup section'),
            ('E5-closed', 'E5/shell/closed-void', e5_closed, 'block less the closed void')):
        jobs.append(job(name, name[:2], cell, fn, derivation=note))
    for name, cell, fn, method, note in (
            ('F4-sphere', 'F4/up-to-face/sphere', f4_sphere, 'analytic-quadrature', 'cap z = 30 - sqrt(400 - x^2 - y^2) over the rectangle'),
            ('F4-cylinder', 'F4/up-to-face/cylinder', f4_cylinder, 'analytic-quadrature', 'cap z = 30 - sqrt(225 - y^2)'),
            ('F4-cone', 'F4/up-to-face/cone', f4_cone, 'analytic-quadrature', 'cap z = 18 + sqrt(x^2 + y^2)'),
            ('F4-plane', 'F4/up-to-face/plane', f4_plane, 'closed-form', 'cap z = 15'),
            ('F4-torus', 'F4/up-to-face/torus', f4_torus, 'closed-form', 'revolved annulus under the torus tube'),
            ('F4-next-sphere', 'F4/up-to-next/sphere', f4_next, 'analytic-quadrature', 'first exit through the sphere below its centre'),
            ('F5-positive', 'F5/taper/positive', f5_positive, 'analytic-quadrature', 'rectangle sections shrinking by tan(10 deg) per unit height'),
            ('F5-negative', 'F5/taper/negative', f5_negative, 'analytic-quadrature', 'rectangle sections growing by tan(10 deg) per unit height')):
        jobs.append(job(name, name[:2], cell, fn, truth_method=method, derivation=note))
    for case_id, cell in FAST_SSI:
        jobs.append(ssi_job(case_id, cell))
    for name in FAST_IMPORTS:
        jobs.append(import_job(name, IMPORT_CELLS[name]))
    return jobs


# Edit chains: build, edit, regenerate, display, export and reopen ------------------------------

CHAIN_STAGES = ['build', 'edit', 'regenerate', 'display', 'export', 'reopen']


def chain_job(name, line, cell, make, note):
    """make(v, parameter) returns a recipe variant built with that parameter."""
    def build(v):
        before, after = make(v, 0), make(v, 1)
        return {'before': before, 'after': after}
    variants = []
    for v in [Variant('base')]:
        built = build(v)
        entry = {'name': v.name,
                 'request': {'adapter': 'chain', 'recipe': built['before']['request']['problem'],
                             'edited': built['after']['request']['problem']}}
        for key, part in (('truth_before', built['before']), ('truth', built['after'])):
            numbers = truth_numbers(part['moments'])
            L = max(hi - lo for lo, hi in zip(*part['box'])) / 1.3
            entry[key] = {'properties': numbers, 'shape': part['shape'], 'scale_mm': L,
                          'witnesses': witnesses(part['shape'], part['box'], seed_of(name + key)),
                          'structure': {'solids': 1, 'voids': 0, 'max_uncertainty_mm': 1e-6, 'seams_required': False}}
            entry['budgets' if key == 'truth' else 'budgets_before'] = budgets(numbers, L, 6 * L * L)
        variants.append(entry)
    checks = [{'name': 'build-mass', 'units': 'mm', 'stage': 'build'},
              {'name': 'edit-mass', 'units': 'mm', 'stage': 'edit'},
              {'name': 'edit-orientation', 'units': 'mm', 'stage': 'edit'},
              {'name': 'names', 'units': 'count', 'stage': 'regenerate'},
              {'name': 'display-mesh', 'units': 'mm', 'stage': 'display'},
              {'name': 'step-structure', 'units': 'count', 'stage': 'export'},
              {'name': 'self-reread', 'units': 'count', 'stage': 'reopen'}]
    return {'id': name, 'line': line, 'cell': cell, 'view': 'workflow', 'intent': 'positive', 'kind': 'chain',
            'stages': CHAIN_STAGES, 'variants': variants, 'checks': checks,
            'truth': {'method': 'closed-form', 'derivation': note, 'independent_of': 'Catallax'},
            'budget': {'max_work': 100_000_000, 'deadline_s': 60},
            'provenance': {'source': 'generated', 'generator': GENERATOR, 'licence': LICENCE}}


def chain_hole(v, edited):
    r = 4 if edited else 3
    steps = [rstock(v, 'b', 'block', None, size=[30, 20, 10]),
             sketch(v, 's', [[{'kind': 'circle', 'id': 'h', 'centre': [15, 10], 'radius': r}]], at(0, 0, 5)),
             {'id': 'cut', 'op': 'extrude_through', 'target': 'b', 'profile': 's'}]
    m = (so.block([30, 20, 10]).moments() - so.cylinder(r, 10, so.Motion(None, (15, 10, 0))).moments()).with_area(
        2 * (600 + 300 + 200) - 2 * PI * r * r + 2 * PI * r * 10)
    spec = csg('subtract', stock_spec(base_stock('block', size=[30, 20, 10])), stock_spec(base_stock('cylinder', at(15, 10, -5), radius=r, height=20)))
    return recipe_variant(v, steps, 'cut', m, spec, (0, 0, 0), (30, 20, 10), 'W-hole')


def chain_round(v, edited):
    r = 3 if edited else 2
    steps = [rstock(v, 'b', 'block', None, size=[20, 20, 10]),
             {'id': 'r', 'op': 'fillet', 'body': 'b', 'radius': v.L(r), 'edges': [edge({'step': 'b', 'role': 'end'}, side('b', 'x_max'))]}]
    m, spec = section_prism([loop(seg((0, 0), (20, 0)), seg((20, 0), (20, 10 - r)), arc((20 - r, 10 - r), r, 0, PI / 2),
                                  seg((20 - r, 10), (0, 10)), seg((0, 10), (0, 0)))], -20, 0, Y_ALONG)
    return recipe_variant(v, steps, 'r', m, spec, (0, 0, 0), (20, 20, 10), 'W-round')


def chain_shell(v, edited):
    t = 3 if edited else 2
    steps = [rstock(v, 'b', 'block', None, size=[40, 30, 12]),
             {'id': 'sh', 'op': 'shell', 'body': 'b', 'open': [{'face': {'step': 'b', 'role': 'end'}}], 'thickness': v.L(t)}]
    w, d, h = 40 - 2 * t, 30 - 2 * t, 12 - t
    area = 2880 + (w * d + 2 * w * h + 2 * d * h) + (1200 - w * d)
    m = (so.block([40, 30, 12]).moments() - so.block([w, d, h], so.Motion(None, (t, t, t))).moments()).with_area(area)
    spec = csg('subtract', stock_spec(base_stock('block', size=[40, 30, 12])), stock_spec(base_stock('block', at(t, t, t), size=[w, d, 14])))
    return recipe_variant(v, steps, 'sh', m, spec, (0, 0, 0), (40, 30, 12), 'W-shell')


def chain_depth(v, edited):
    depth = 9 if edited else 7
    pts = [(0, 0), (10, 0), (10, 4), (4, 4), (4, 10), (0, 10)]
    lp = [{'kind': 'line', 'id': f'l{i}', 'to': list(p)} for i, p in enumerate(pts[1:] + pts[:1])]
    steps = [sketch(v, 's', [lp]), {'id': 'e', 'op': 'extrude', 'profile': 's', 'distance': v.L(depth)}]
    spec = prism_spec([loop(*poly(*pts))], 0, depth)
    return recipe_variant(v, steps, 'e', so.shape_from_json(spec).moments(), spec, (0, 0, 0), (10, 10, depth), 'W-depth')


CHAINS = [('W-hole', 'F1', 'F1/workflow/through-edit', chain_hole, 'through hole of radius 3, edited to 4'),
          ('W-round', 'E1', 'E1/workflow/radius-edit', chain_round, 'edge round of radius 2, edited to 3'),
          ('W-shell', 'E5', 'E5/workflow/thickness-edit', chain_shell, 'open shell of thickness 2, edited to 3'),
          ('W-depth', 'F1', 'F1/workflow/depth-edit', chain_depth, 'L prism of depth 7, edited to 9')]


def all_fast():
    jobs = fast_jobs()
    jobs += [chain_job(*c) for c in CHAINS]
    return jobs


def deep_jobs():
    """Every fast job, the slow Boolean, the spline imports, and every other pair of the fetched SSI corpus."""
    jobs = all_fast()
    jobs += [job(name, 'S2', cell, fn, derivation=note, budget=DEEP_BUDGET) for name, cell, fn, note in DEEP_BOOLEANS]
    for name in DEEP_IMPORTS:
        jobs.append(import_job(name, IMPORT_CELLS[name]))
    index = json.loads((HERE / SSI_INDEX).read_text())
    if index['commit'] != SSI_PROVENANCE['commit']:
        raise SystemExit('the SSI index is not at the pinned commit; refresh it with --vendor-ssi')
    vendored = {case for case, _ in FAST_SSI}
    for case_id, entry in sorted(index['cases'].items()):
        if case_id not in vendored:
            jobs.append(ssi_job(case_id, entry['cell'], pinned=entry['sha256']))
    return jobs


def manifest(name, jobs, register, controls=None):
    m = {'format': scorecard.MANIFEST_FORMAT, 'name': name, 'version': '1', 'register_sha256': scorecard.digest(register),
         'generator': GENERATOR, 'file_tolerance_mm': FILE_TOLERANCE, 'jobs': jobs}
    if controls is not None:
        m['controls'] = controls
    return scorecard.freeze(m)


def thin_ssi(source, target, ids):
    """Copy SSI cases with each expected branch cut to at most 1001 evenly spaced points."""
    target.mkdir(parents=True, exist_ok=True)
    for case_id in ids:
        case = json.loads((source / 'cases' / 'data' / f'{case_id}.json').read_text())
        for key in ('branches', 'coincident_regions'):
            for item in case['expected'].get(key, []):
                field = 'points' if key == 'branches' else 'boundary'
                pts = item[field]
                if len(pts) > 1001:
                    step = (len(pts) - 1) / 1000
                    item[field] = [pts[round(k * step)] for k in range(1001)]
        (target / f'{case_id}.json').write_text(json.dumps(case, separators=(',', ':')) + '\n')


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--out', default=str(HERE / 'manifests'))
    p.add_argument('--vendor-ssi', help='an SSI corpus checkout at the pinned commit, to refresh data/ssi')
    p.add_argument('--vendor-step', help='a step-conformance checkout at the pinned commit, to refresh data/step-conformance')
    a = p.parse_args()
    if a.vendor_ssi:
        thin_ssi(Path(a.vendor_ssi), HERE / 'data' / 'ssi', [case for case, _ in FAST_SSI])
        index_ssi(Path(a.vendor_ssi))
    if a.vendor_step:
        target = HERE / CONFORMANCE
        target.mkdir(parents=True, exist_ok=True)
        for name in FAST_IMPORTS + DEEP_IMPORTS:
            for suffix in ('.step', '.truth.json'):
                data = (Path(a.vendor_step) / 'corpus' / 'generated' / f'{name}{suffix}').read_bytes()
                (target / f'{name}{suffix}').write_bytes(data)
    register = scorecard.load_register()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    from controls import CONTROLS  # noqa: E402
    for name, jobs, controls in (('fast', all_fast(), CONTROLS), ('deep', deep_jobs(), CONTROLS)):
        m = manifest(name, jobs, register, controls)
        scorecard.validate_manifest(m, register)
        (out / f'{name}.json').write_text(json.dumps(m, indent=1, sort_keys=True) + '\n')
        print(name, len(m['jobs']), m['sha256'])


if __name__ == '__main__':
    main()
