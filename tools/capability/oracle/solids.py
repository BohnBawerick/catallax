"""Truth for generated jobs, derived from their dimensions alone.

A truth solid is built from pieces: prisms of a planar region and full
revolutions of a planar region, placed by a rigid motion. Regions are closed
loops of line segments and circular arcs. Mass properties come from exact
boundary integrals of polynomial integrands (Green's theorem), evaluated with
Gauss-Legendre quadrature that is exact on segments and converges to machine
precision on arcs. Membership uses a separate constructive description, so a
job can state both what its solid weighs and which points it contains.
"""
import math
from fractions import Fraction

from .brep import gauss

TAU = 2 * math.pi


def num(value):
    """Exact rational strings from the recipe grammar, or plain numbers."""
    if isinstance(value, str):
        return float(Fraction(value))
    return float(value)


# Rigid motions ----------------------------------------------------------------

def quaternion_matrix(q):
    w, x, y, z = (Fraction(v) if isinstance(v, str) else Fraction(v) for v in q)
    n = w * w + x * x + y * y + z * z
    if n == 0:
        raise ValueError('zero quaternion')
    m = [[w * w + x * x - y * y - z * z, 2 * (x * y - w * z), 2 * (x * z + w * y)],
         [2 * (x * y + w * z), w * w - x * x + y * y - z * z, 2 * (y * z - w * x)],
         [2 * (x * z - w * y), 2 * (y * z + w * x), w * w - x * x - y * y + z * z]]
    return [[float(v / n) for v in row] for row in m]


class Motion:
    """p -> R p + t."""

    def __init__(self, rotation=None, translation=(0, 0, 0)):
        self.R = rotation or [[1.0, 0, 0], [0, 1.0, 0], [0, 0, 1.0]]
        self.t = tuple(num(v) for v in translation)

    @classmethod
    def pose(cls, pose):
        if not pose:
            return cls()
        return cls(quaternion_matrix(pose['rotation']), pose['translation'])

    @classmethod
    def frame(cls, origin, z, x):
        z = _unit(z)
        x = _unit(_sub(x, _mul(z, _dot(x, z))))
        y = _cross(z, x)
        return cls([[x[i], y[i], z[i]] for i in range(3)], origin)

    def apply(self, p):
        return tuple(sum(self.R[i][j] * p[j] for j in range(3)) + self.t[i] for i in range(3))

    def vector(self, v):
        return tuple(sum(self.R[i][j] * v[j] for j in range(3)) for i in range(3))

    def inverse(self, p):
        d = [p[i] - self.t[i] for i in range(3)]
        return tuple(sum(self.R[j][i] * d[j] for j in range(3)) for i in range(3))

    def then(self, outer):
        """outer after self."""
        R = [[sum(outer.R[i][k] * self.R[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
        return Motion(R, outer.apply(self.t))


def _sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def _mul(a, s):
    return tuple(x * s for x in a)


def _dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def _cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def _unit(a):
    n = math.sqrt(_dot(a, a))
    return tuple(x / n for x in a)


# Planar regions -----------------------------------------------------------------

class Seg:
    def __init__(self, a, b):
        self.a, self.b = tuple(map(num, a)), tuple(map(num, b))

    def points(self, n):
        return [(self.a[0] + (self.b[0] - self.a[0]) * k / n, self.a[1] + (self.b[1] - self.a[1]) * k / n) for k in range(n + 1)]

    def integrate(self, f):
        """Integral of f(s, t, ds, dt) d(lambda) over the segment."""
        (s0, t0), (s1, t1) = self.a, self.b
        ds, dt = s1 - s0, t1 - t0
        total = 0.0
        for x, w in gauss(8):
            lam = (x + 1) / 2
            total += w / 2 * f(s0 + lam * ds, t0 + lam * dt, ds, dt)
        return total

    def crossings(self, s, t):
        (s0, t0), (s1, t1) = self.a, self.b
        if (t0 > t) == (t1 > t):
            return 0
        x = s0 + (t - t0) * (s1 - s0) / (t1 - t0)
        return 1 if x > s else 0


class Arc:
    """The circle about centre with radius r, from angle a0 through sweep (signed)."""

    def __init__(self, centre, r, a0, sweep):
        self.c, self.r, self.a0, self.sweep = tuple(map(num, centre)), num(r), float(a0), float(sweep)

    def at(self, theta):
        return (self.c[0] + self.r * math.cos(theta), self.c[1] + self.r * math.sin(theta))

    def points(self, n):
        return [self.at(self.a0 + self.sweep * k / n) for k in range(n + 1)]

    def integrate(self, f):
        pieces = max(1, math.ceil(abs(self.sweep) / (math.pi / 8)))
        h = self.sweep / pieces
        total = 0.0
        for k in range(pieces):
            mid = self.a0 + h * (k + 0.5)
            for x, w in gauss(16):
                th = mid + h / 2 * x
                s, t = self.at(th)
                total += w * h / 2 * f(s, t, -self.r * math.sin(th), self.r * math.cos(th))
        return total

    def crossings(self, s, t):
        dy = t - self.c[1]
        if abs(dy) >= self.r:
            return 0
        dx = math.sqrt(self.r * self.r - dy * dy)
        count = 0
        for x in (self.c[0] - dx, self.c[0] + dx):
            if x <= s:
                continue
            theta = math.atan2(dy, x - self.c[0])
            lo, hi = sorted((self.a0, self.a0 + self.sweep))
            k = math.floor((theta - lo) / TAU)
            theta -= k * TAU
            if lo <= theta < hi or abs(self.sweep) >= TAU - 1e-15:
                count += 1
        return count


class Ell:
    """An elliptic arc: centre + cos(theta) A + sin(theta) B, B = perp(A) * ratio."""

    def __init__(self, centre, axis, ratio, a0=0.0, sweep=TAU):
        self.c = tuple(map(num, centre))
        self.A = tuple(map(num, axis))
        k = num(ratio)
        self.B = (-self.A[1] * k, self.A[0] * k)
        self.a0, self.sweep = float(a0), float(sweep)

    def at(self, th):
        return (self.c[0] + math.cos(th) * self.A[0] + math.sin(th) * self.B[0],
                self.c[1] + math.cos(th) * self.A[1] + math.sin(th) * self.B[1])

    def integrate(self, f):
        pieces = max(1, math.ceil(abs(self.sweep) / (math.pi / 8)))
        h = self.sweep / pieces
        total = 0.0
        for k in range(pieces):
            mid = self.a0 + h * (k + 0.5)
            for x, w in gauss(16):
                th = mid + h / 2 * x
                s, t = self.at(th)
                ds = -math.sin(th) * self.A[0] + math.cos(th) * self.B[0]
                dt = -math.sin(th) * self.A[1] + math.cos(th) * self.B[1]
                total += w * h / 2 * f(s, t, ds, dt)
        return total

    def crossings(self, s, t):
        """Crossings of the ray from (s, t) towards +s, solved exactly on the ellipse."""
        R = math.hypot(self.A[1], self.B[1])
        if R == 0:
            return 0
        c = (t - self.c[1]) / R
        if abs(c) >= 1:
            return 0
        phi = math.atan2(self.B[1], self.A[1])
        count = 0
        lo, hi = sorted((self.a0, self.a0 + self.sweep))
        full = abs(self.sweep) >= TAU - 1e-15
        for theta in (phi + math.acos(c), phi - math.acos(c)):
            if not full:
                theta = lo + (theta - lo) % TAU
                if not lo <= theta < hi:
                    continue
            if self.at(theta)[0] > s:
                count += 1
        return count


def rectangle(w, h, x0=0, y0=0):
    x0, y0, w, h = num(x0), num(y0), num(w), num(h)
    pts = [(x0, y0), (x0 + w, y0), (x0 + w, y0 + h), (x0, y0 + h)]
    return [Seg(pts[i], pts[(i + 1) % 4]) for i in range(4)]


def polygon(points):
    pts = [tuple(map(num, p)) for p in points]
    return [Seg(pts[i], pts[(i + 1) % len(pts)]) for i in range(len(pts))]


def circle(cx, cy, r):
    return [Arc((cx, cy), r, 0.0, TAU)]


class Region:
    """Loops of pieces. Each loop's own orientation is normalized; sign +1 adds and -1 removes."""

    def __init__(self, *loops):
        self.loops = [loop if isinstance(loop, tuple) else (1, loop) for loop in loops]
        self._orient = [self._raw(pieces, 0, 0) for _, pieces in self.loops]
        if any(abs(o) == 0 for o in self._orient):
            raise ValueError('degenerate loop')

    @staticmethod
    def _raw(pieces, p, q):
        # Green: integral of s^p t^q dA = loop integral of s^(p+1) t^q / (p+1) dt.
        return sum(piece.integrate(lambda s, t, ds, dt: s ** (p + 1) * t ** q / (p + 1) * dt) for piece in pieces)

    def moment(self, p, q):
        return sum(sign * math.copysign(1, o) * self._raw(pieces, p, q)
                   for (sign, pieces), o in zip(self.loops, self._orient))

    def line_integral(self, f):
        """Integral over the boundary of f(s, t) ds (unsigned arc length)."""
        # Each piece's integral is signed by its direction of travel; the
        # integrand is nonnegative, so its size is the unsigned integral.
        return sum(abs(piece.integrate(lambda s, t, ds, dt: f(s, t) * math.hypot(ds, dt)))
                   for _, pieces in self.loops for piece in pieces)

    def contains(self, s, t):
        inside = 0
        for sign, pieces in self.loops:
            if sum(piece.crossings(s, t) for piece in pieces) % 2:
                inside += sign
        return inside > 0


# Moments ------------------------------------------------------------------------

class Moments:
    """Volume, first moments S and second moments M (integral of x_i x_j) about the world origin."""

    def __init__(self, V=0.0, S=(0.0, 0.0, 0.0), M=None, area=None):
        self.V, self.S = V, tuple(S)
        self.M = M or [[0.0] * 3 for _ in range(3)]
        self.area = area

    def __add__(self, other):
        # The area of a sum or difference is not the sum of the areas, so a
        # composite truth states its area explicitly with with_area().
        area = None
        return Moments(self.V + other.V, tuple(a + b for a, b in zip(self.S, other.S)),
                       [[self.M[i][j] + other.M[i][j] for j in range(3)] for i in range(3)], area)

    def __neg__(self):
        return Moments(-self.V, tuple(-x for x in self.S), [[-x for x in row] for row in self.M],
                       None if self.area is None else -self.area)

    def __sub__(self, other):
        return self + (-other)

    def moved(self, motion):
        R, t, V = motion.R, motion.t, self.V
        RS = motion.vector(self.S)
        RM = [[sum(R[i][k] * self.M[k][l] * R[j][l] for k in range(3) for l in range(3)) for j in range(3)] for i in range(3)]
        M = [[RM[i][j] + RS[i] * t[j] + t[i] * RS[j] + V * t[i] * t[j] for j in range(3)] for i in range(3)]
        return Moments(V, tuple(RS[i] + V * t[i] for i in range(3)), M, self.area)

    def with_area(self, area):
        return Moments(self.V, self.S, self.M, area)

    def properties(self):
        V = self.V
        c = [s / V for s in self.S]
        C = [[self.M[i][j] - V * c[i] * c[j] for j in range(3)] for i in range(3)]
        trace = C[0][0] + C[1][1] + C[2][2]
        inertia = [[(trace if i == j else 0.0) - C[i][j] for j in range(3)] for i in range(3)]
        out = {'volume': V, 'centroid': c, 'inertia': inertia}
        if self.area is not None:
            out['area'] = self.area
        return out


def prism(region, z0, z1):
    """The region in local x, y swept from z0 to z1 along local z."""
    z0, z1 = num(z0), num(z1)
    L, L2, L3 = z1 - z0, (z1 ** 2 - z0 ** 2) / 2, (z1 ** 3 - z0 ** 3) / 3
    m = region.moment
    A = m(0, 0)
    M = [[m(2, 0) * L, m(1, 1) * L, m(1, 0) * L2],
         [m(1, 1) * L, m(0, 2) * L, m(0, 1) * L2],
         [m(1, 0) * L2, m(0, 1) * L2, A * L3]]
    perimeter = region.line_integral(lambda s, t: 1.0)
    return Moments(A * L, (m(1, 0) * L, m(0, 1) * L, A * L2), M, 2 * A + perimeter * L)


def revolve(region):
    """A full turn about local z of a region in the (axial, radial) half-plane."""
    m = region.moment
    M = [[math.pi * m(0, 3), 0.0, 0.0], [0.0, math.pi * m(0, 3), 0.0], [0.0, 0.0, TAU * m(2, 1)]]
    area = TAU * region.line_integral(lambda a, r: r)
    return Moments(TAU * m(0, 1), (0.0, 0.0, TAU * m(1, 1)), M, area)


class Shape:
    def contains(self, p):
        raise NotImplementedError


def revolve_sector(region, phi0, phi1):
    """A partial turn, from angle phi0 to phi1 about local z, of a region in the (axial, radial) half-plane."""
    m = region.moment
    dphi = phi1 - phi0
    c1, s1 = math.sin(phi1) - math.sin(phi0), math.cos(phi0) - math.cos(phi1)
    cc = dphi / 2 + (math.sin(2 * phi1) - math.sin(2 * phi0)) / 4
    ss = dphi / 2 - (math.sin(2 * phi1) - math.sin(2 * phi0)) / 4
    cs = (math.sin(phi1) ** 2 - math.sin(phi0) ** 2) / 2
    M = [[m(0, 3) * cc, m(0, 3) * cs, m(1, 2) * c1],
         [m(0, 3) * cs, m(0, 3) * ss, m(1, 2) * s1],
         [m(1, 2) * c1, m(1, 2) * s1, dphi * m(2, 1)]]
    return Moments(dphi * m(0, 1), (m(0, 2) * c1, m(0, 2) * s1, dphi * m(1, 1)), M)


def grid(f, x0, x1, y0, y1, blocks=4, n=20):
    """Gauss-Legendre over a rectangle of a vector-valued smooth integrand."""
    total = None
    hx, hy = (x1 - x0) / blocks, (y1 - y0) / blocks
    nodes = gauss(n)
    for i in range(blocks):
        for j in range(blocks):
            cx, cy = x0 + hx * (i + 0.5), y0 + hy * (j + 0.5)
            for u, wu in nodes:
                for v, wv in nodes:
                    value = f(cx + hx / 2 * u, cy + hy / 2 * v)
                    if total is None:
                        total = [0.0] * len(value)
                    weight = wu * wv * hx * hy / 4
                    for k, item in enumerate(value):
                        total[k] += weight * item
    return total


def height(surface):
    """h(x, y) and its gradient for the first-hit caps the generated jobs use."""
    kind = surface['kind']
    if kind == 'constant':
        c = num(surface['z'])
        return lambda x, y: (c, 0.0, 0.0)
    if kind == 'sphere-below':
        cx, cy, cz = map(num, surface['centre'])
        R = num(surface['radius'])

        def f(x, y):
            q = math.sqrt(R * R - (x - cx) ** 2 - (y - cy) ** 2)
            return cz - q, (x - cx) / q, (y - cy) / q
        return f
    if kind == 'cylinder-x-below':
        cy, cz = num(surface['y']), num(surface['z'])
        R = num(surface['radius'])

        def f(x, y):
            q = math.sqrt(R * R - (y - cy) ** 2)
            return cz - q, 0.0, (y - cy) / q
        return f
    if kind == 'cone-wall':
        k0, k1 = num(surface['offset']), num(surface['slope'])

        def f(x, y):
            rho = math.hypot(x, y)
            return k0 + k1 * rho, k1 * x / rho, k1 * y / rho
        return f
    raise ValueError(kind)


class HeightPrism(Shape):
    """Points over a rectangle from z = 0 up to a smooth cap z = h(x, y)."""

    def __init__(self, rect, surface, motion=None):
        self.x0, self.y0, self.x1, self.y1 = map(num, rect)
        self.h = height(surface)
        self.motion = motion or Motion()

    def contains(self, p):
        x, y, z = self.motion.inverse(p)
        return self.x0 < x < self.x1 and self.y0 < y < self.y1 and 0 < z < self.h(x, y)[0]

    def moments(self):
        def f(x, y):
            h, hx, hy = self.h(x, y)
            return [h, x * h, y * h, h * h / 2, x * x * h, y * y * h, h ** 3 / 3, x * y * h, x * h * h / 2, y * h * h / 2,
                    math.sqrt(1 + hx * hx + hy * hy)]
        V, Sx, Sy, Sz, Sxx, Syy, Szz, Sxy, Sxz, Syz, top = grid(f, self.x0, self.x1, self.y0, self.y1)
        sides = 0.0
        for (ax, ay), (bx, by) in (((self.x0, self.y0), (self.x1, self.y0)), ((self.x1, self.y0), (self.x1, self.y1)),
                                   ((self.x1, self.y1), (self.x0, self.y1)), ((self.x0, self.y1), (self.x0, self.y0))):
            length = math.hypot(bx - ax, by - ay)
            sides += Seg((ax, ay), (bx, by)).integrate(lambda x, y, dx, dy: self.h(x, y)[0]) * length
        area = (self.x1 - self.x0) * (self.y1 - self.y0) + top + sides
        m = Moments(V, (Sx, Sy, Sz), [[Sxx, Sxy, Sxz], [Sxy, Syy, Syz], [Sxz, Syz, Szz]], area)
        return m.moved(self.motion)


class TaperBox(Shape):
    """A rectangle centred at (cx, cy) swept up to height h, each side drafted inward by angle (degrees)."""

    def __init__(self, cx, cy, w, d, h, degrees, motion=None):
        self.cx, self.cy, self.w, self.d, self.h = map(num, (cx, cy, w, d, h))
        self.k = math.tan(math.radians(num(degrees)))
        self.motion = motion or Motion()

    def half(self, z):
        return self.w / 2 - self.k * z, self.d / 2 - self.k * z

    def contains(self, p):
        x, y, z = self.motion.inverse(p)
        if not 0 < z < self.h:
            return False
        a, b = self.half(z)
        return abs(x - self.cx) < a and abs(y - self.cy) < b

    def moments(self):
        def f(z):
            a, b = self.half(z)
            A = 4 * a * b
            Ixx, Iyy = A * a * a / 3, A * b * b / 3
            cx, cy = self.cx, self.cy
            return [A, A * cx, A * cy, A * z, Ixx + A * cx * cx, Iyy + A * cy * cy, A * z * z,
                    A * cx * cy, A * cx * z, A * cy * z]
        n = gauss(8)
        tot = [0.0] * 10
        for x, w in n:
            z = self.h / 2 * (x + 1)
            for i, v in enumerate(f(z)):
                tot[i] += w * self.h / 2 * v
        V, Sx, Sy, Sz, Sxx, Syy, Szz, Sxy, Sxz, Syz = tot
        a0, b0 = self.half(0)
        a1, b1 = self.half(self.h)
        slant = self.h / math.cos(math.atan(self.k))
        area = 4 * a0 * b0 + 4 * a1 * b1 + 2 * (a0 + a1) * slant + 2 * (b0 + b1) * slant
        m = Moments(V, (Sx, Sy, Sz), [[Sxx, Sxy, Sxz], [Sxy, Syy, Syz], [Sxz, Syz, Szz]], area)
        return m.moved(self.motion)


class SectorRevolution(Shape):
    def __init__(self, region, phi0, phi1, motion=None):
        self.region, self.phi0, self.phi1, self.motion = region, num(phi0), num(phi1), motion or Motion()

    def contains(self, p):
        x, y, z = self.motion.inverse(p)
        phi = math.atan2(y, x)
        while phi < self.phi0:
            phi += TAU
        while phi >= self.phi0 + TAU:
            phi -= TAU
        return phi < self.phi1 and self.region.contains(z, math.hypot(x, y))

    def moments(self):
        return revolve_sector(self.region, self.phi0, self.phi1).moved(self.motion)


# Membership ---------------------------------------------------------------------

class Prism(Shape):
    def __init__(self, region, z0, z1, motion=None):
        self.region, self.z0, self.z1, self.motion = region, num(z0), num(z1), motion or Motion()

    def contains(self, p):
        x, y, z = self.motion.inverse(p)
        return self.z0 < z < self.z1 and self.region.contains(x, y)

    def moments(self):
        return prism(self.region, self.z0, self.z1).moved(self.motion)


class Revolution(Shape):
    def __init__(self, region, motion=None):
        self.region, self.motion = region, motion or Motion()

    def contains(self, p):
        x, y, z = self.motion.inverse(p)
        return self.region.contains(z, math.hypot(x, y))

    def moments(self):
        return revolve(self.region).moved(self.motion)


class Halfspace(Shape):
    """Points with (p - point) . normal < 0."""

    def __init__(self, point, normal):
        self.point, self.normal = tuple(map(num, point)), tuple(map(num, normal))

    def contains(self, p):
        return _dot(_sub(p, self.point), self.normal) < 0


class Csg(Shape):
    def __init__(self, op, *parts):
        self.op, self.parts = op, parts

    def contains(self, p):
        if self.op == 'union':
            return any(part.contains(p) for part in self.parts)
        if self.op == 'intersect':
            return all(part.contains(p) for part in self.parts)
        if self.op == 'subtract':
            return self.parts[0].contains(p) and not any(part.contains(p) for part in self.parts[1:])
        raise ValueError(self.op)


def moved(shape, motion):
    """A copy of a shape tree placed by motion after its own placement."""
    if isinstance(shape, Prism):
        return Prism(shape.region, shape.z0, shape.z1, shape.motion.then(motion))
    if isinstance(shape, Revolution):
        return Revolution(shape.region, shape.motion.then(motion))
    if isinstance(shape, Halfspace):
        return Halfspace(motion.apply(shape.point), motion.vector(shape.normal))
    if isinstance(shape, Csg):
        return Csg(shape.op, *(moved(part, motion) for part in shape.parts))
    raise TypeError(shape)


class Scaled(Shape):
    """A shape scaled by s about the origin."""

    def __init__(self, shape, s):
        self.shape, self.s = shape, num(s)

    def contains(self, p):
        return self.shape.contains(tuple(x / self.s for x in p))


class Placed(Shape):
    def __init__(self, shape, motion):
        self.shape, self.motion = shape, motion

    def contains(self, p):
        return self.shape.contains(self.motion.inverse(p))


def motion_from_json(spec):
    if spec is None:
        return Motion()
    if 'rotation' in spec:
        return Motion.pose(spec)
    if 'z' in spec:
        return Motion.frame(tuple(map(num, spec['origin'])), tuple(map(num, spec['z'])), tuple(map(num, spec['x'])))
    raise ValueError(f'motion {spec}')


def region_from_json(loops):
    out = []
    for loop in loops:
        pieces = []
        for piece in loop['pieces']:
            kind = piece[0]
            if kind == 'seg':
                pieces.append(Seg(piece[1], piece[2]))
            elif kind == 'arc':
                pieces.append(Arc(piece[1], piece[2], num(piece[3]), num(piece[4])))
            elif kind == 'circle':
                pieces.append(Arc(piece[1], piece[2], 0.0, TAU))
            elif kind == 'polygon':
                pieces.extend(polygon(piece[1]))
            elif kind == 'ellipse':
                pieces.append(Ell(piece[1], piece[2], piece[3]))
            else:
                raise ValueError(kind)
        out.append((loop.get('sign', 1), pieces))
    return Region(*out)


def shape_from_json(spec):
    """The constructive truth a manifest stores for membership witnesses."""
    if 'prism' in spec:
        p = spec['prism']
        return Prism(region_from_json(p['loops']), p['z'][0], p['z'][1], motion_from_json(p.get('frame')))
    if 'revolution' in spec:
        p = spec['revolution']
        return Revolution(region_from_json(p['loops']), motion_from_json(p.get('frame')))
    if 'stock' in spec:
        return stock(spec['stock'])
    if 'sector' in spec:
        p = spec['sector']
        return SectorRevolution(region_from_json(p['loops']), p['phi'][0], p['phi'][1], motion_from_json(p.get('frame')))
    if 'heightfield' in spec:
        p = spec['heightfield']
        return HeightPrism(p['rect'], p['surface'], motion_from_json(p.get('frame')))
    if 'taper' in spec:
        p = spec['taper']
        return TaperBox(*p['box'], motion_from_json(p.get('frame')))
    if 'halfspace' in spec:
        return Halfspace(spec['halfspace']['point'], spec['halfspace']['normal'])
    if 'csg' in spec:
        return Csg(spec['csg'], *(shape_from_json(part) for part in spec['parts']))
    if 'scaled' in spec:
        return Scaled(shape_from_json(spec['shape']), spec['scaled'])
    if 'moved' in spec:
        return Placed(shape_from_json(spec['shape']), motion_from_json(spec['moved']))
    raise ValueError(f'shape {list(spec)}')


# Stock solids, in their recipe and question frames -----------------------------

def block(size, motion=None):
    sx, sy, sz = map(num, size)
    return Prism(Region(rectangle(sx, sy)), 0, sz, motion)


def cylinder(radius, height, motion=None):
    return Prism(Region(circle(0, 0, radius)), 0, height, motion)


def sphere(radius, motion=None):
    r = num(radius)
    return Revolution(Region([Seg((r, 0), (-r, 0)), Arc((0, 0), r, math.pi, -math.pi)]), motion)


def cone(base_radius, top_radius, height, motion=None):
    rb, rt, h = num(base_radius), num(top_radius), num(height)
    points = [(0, 0), (h, 0), (h, rt), (0, rb)] if rt > 0 else [(0, 0), (h, 0), (0, rb)]
    return Revolution(Region(polygon(points)), motion)


def torus(major, minor, motion=None):
    return Revolution(Region(circle(0, num(major), minor)), motion)


def stock(spec, motion=None):
    """A question operand or recipe stock step as a Shape."""
    kind = spec.get('shape') or spec.get('op')
    pose = Motion.pose(spec.get('pose'))
    place = pose.then(motion) if motion else pose
    if kind == 'block':
        return block(spec['size'], place)
    if kind == 'cylinder':
        return cylinder(spec['radius'], spec['height'], place)
    if kind == 'sphere':
        return sphere(spec['radius'], place)
    if kind == 'cone':
        return cone(spec['base_radius'], spec['top_radius'], spec['height'], place)
    if kind == 'torus':
        return torus(spec['major'], spec['minor'], place)
    raise ValueError(kind)


def revolved_profile(solid):
    """A step-conformance truth record (a profile in (axial, radial) turned about an axis) as a shape spec."""
    pieces = []
    for item in solid['profile']:
        if 'segment' in item:
            s = item['segment']
            pieces.append(['seg', [float(x) for x in s['from']], [float(x) for x in s['to']]])
        else:
            a = item['arc']
            pieces.append(['arc', [float(x) for x in a['center']], float(a['radius']), float(a['start']), float(a['sweep'])])
    axis = [float(x) for x in solid['axis']]
    ref = [1.0, 0.0, 0.0] if abs(axis[0]) < 0.9 else [0.0, 1.0, 0.0]
    frame = {'origin': [float(x) for x in solid['origin']], 'z': axis, 'x': ref}
    return {'revolution': {'loops': [{'sign': 1, 'pieces': pieces}], 'frame': frame}}
