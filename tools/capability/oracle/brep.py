"""Independent geometry of a STEP B-rep, read from the file alone.

The integrator computes volume, area, first and second moments of a solid
from its exact analytic faces. Each face integral is turned into a boundary
integral with Green's theorem: for a face with surface S(u, v) and integrand
g(u, v), the integral of g over the face is the loop integral of -H du,
where H(u, v) is the integral of g in v from a fixed v0. H is periodic in u,
so seams need no special treatment. Sphere faces that contain the pole at
v = pi/2 get that pole's term added, and torus faces take v0 outside their
own v-range. Quadrature is Gauss-Legendre, run twice at different
resolutions; the difference is reported as the quadrature error. This is a
converged numerical integral of exact geometry, not an interval enclosure.
"""
import math
from functools import lru_cache

from .part21 import Enum, Ref, Typed, parse

TAU = 2 * math.pi


class StepError(ValueError):
    pass


class Unsupported(StepError):
    """Geometry this oracle does not evaluate; the check is indeterminate."""


def add(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def mul(a, s):
    return (a[0] * s, a[1] * s, a[2] * s)


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def norm(a):
    return math.sqrt(dot(a, a))


def unit(a):
    n = norm(a)
    if n == 0:
        raise StepError('zero-length direction')
    return mul(a, 1 / n)


@lru_cache(maxsize=None)
def gauss(n):
    """Gauss-Legendre nodes and weights on [-1, 1]."""
    nodes, weights = [], []
    for i in range(1, n + 1):
        x = math.cos(math.pi * (i - 0.25) / (n + 0.5))
        for _ in range(100):
            p0, p1 = 1.0, x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - 1)
            step = p1 / dp
            x -= step
            if abs(step) < 1e-16:
                break
        nodes.append(x)
        weights.append(2 / ((1 - x * x) * dp * dp))
    return tuple(zip(nodes, weights))


def integrate(f, a, b, n, pieces=1):
    """Integrate a vector-valued f over [a, b] with n-point Gauss on equal pieces."""
    total = None
    h = (b - a) / pieces
    for k in range(pieces):
        lo = a + k * h
        mid, half = lo + h / 2, h / 2
        for x, w in gauss(n):
            value = f(mid + half * x)
            if total is None:
                total = [0.0] * len(value)
            for i, item in enumerate(value):
                total[i] += w * half * item
    return total or []


class Frame:
    def __init__(self, origin, z, x):
        self.o = origin
        self.z = unit(z)
        x = sub(x, mul(self.z, dot(x, self.z)))
        self.x = unit(x)
        self.y = cross(self.z, self.x)

    def local(self, p):
        d = sub(p, self.o)
        return (dot(d, self.x), dot(d, self.y), dot(d, self.z))

    def local_vector(self, d):
        return (dot(d, self.x), dot(d, self.y), dot(d, self.z))

    def world(self, a, b, c):
        return add(self.o, add(mul(self.x, a), add(mul(self.y, b), mul(self.z, c))))

    def world_vector(self, a, b, c):
        return add(mul(self.x, a), add(mul(self.y, b), mul(self.z, c)))


# Curves --------------------------------------------------------------------

class Line:
    kind = 'line'
    period = None

    def __init__(self, origin, vector):
        self.o, self.v = origin, vector

    def point(self, t):
        return add(self.o, mul(self.v, t))

    def deriv(self, t):
        return self.v

    def param(self, p):
        return dot(sub(p, self.o), self.v) / dot(self.v, self.v)

    def pieces(self, a, b):
        return 1


class Circle:
    kind = 'circle'
    period = TAU

    def __init__(self, frame, radius):
        self.f, self.r = frame, radius

    def point(self, t):
        return self.f.world(self.r * math.cos(t), self.r * math.sin(t), 0.0)

    def deriv(self, t):
        return self.f.world_vector(-self.r * math.sin(t), self.r * math.cos(t), 0.0)

    def param(self, p):
        x, y, _ = self.f.local(p)
        return math.atan2(y, x) % TAU

    def pieces(self, a, b):
        return max(1, math.ceil(abs(b - a) / (math.pi / 8)))


class Ellipse(Circle):
    kind = 'ellipse'

    def __init__(self, frame, a, b):
        self.f, self.a, self.b = frame, a, b

    def point(self, t):
        return self.f.world(self.a * math.cos(t), self.b * math.sin(t), 0.0)

    def deriv(self, t):
        return self.f.world_vector(-self.a * math.sin(t), self.b * math.cos(t), 0.0)

    def param(self, p):
        x, y, _ = self.f.local(p)
        return math.atan2(y / self.b, x / self.a) % TAU


class Hyperbola:
    kind = 'hyperbola'
    period = None

    def __init__(self, frame, a, b):
        self.f, self.a, self.b = frame, a, b

    def point(self, t):
        return self.f.world(self.a * math.cosh(t), self.b * math.sinh(t), 0.0)

    def deriv(self, t):
        return self.f.world_vector(self.a * math.sinh(t), self.b * math.cosh(t), 0.0)

    def param(self, p):
        return math.asinh(self.f.local(p)[1] / self.b)

    def pieces(self, a, b):
        return max(2, math.ceil(abs(b - a) / 0.25))


class Parabola:
    kind = 'parabola'
    period = None

    def __init__(self, frame, focal):
        self.f, self.c = frame, focal

    def point(self, t):
        return self.f.world(self.c * t * t, 2 * self.c * t, 0.0)

    def deriv(self, t):
        return self.f.world_vector(2 * self.c * t, 2 * self.c, 0.0)

    def param(self, p):
        return self.f.local(p)[1] / (2 * self.c)

    def pieces(self, a, b):
        return 2


class BSplineCurve:
    kind = 'bspline'
    period = None

    def __init__(self, degree, points, knots, weights=None):
        self.p, self.cp, self.U = degree, points, knots
        self.w = weights or [1.0] * len(points)
        self.spans = sorted({(knots[i], knots[i + 1]) for i in range(len(knots) - 1) if knots[i + 1] > knots[i]})
        self.lo, self.hi = knots[degree], knots[len(knots) - degree - 1]

    def basis(self, t, derivative):
        p, U = self.p, self.U
        n = len(self.cp) - 1
        if t >= U[n + 1]:
            span = n
        elif t <= U[p]:
            span = p
        else:
            span = max(i for i in range(p, n + 1) if U[i] <= t)
        # Piegl and Tiller A2.3 with one derivative.
        ndu = [[0.0] * (p + 1) for _ in range(p + 1)]
        ndu[0][0] = 1.0
        left, right = [0.0] * (p + 1), [0.0] * (p + 1)
        for j in range(1, p + 1):
            left[j] = t - U[span + 1 - j]
            right[j] = U[span + j] - t
            saved = 0.0
            for r in range(j):
                ndu[j][r] = right[r + 1] + left[j - r]
                temp = ndu[r][j - 1] / ndu[j][r]
                ndu[r][j] = saved + right[r + 1] * temp
                saved = left[j - r] * temp
            ndu[j][j] = saved
        values = [ndu[j][p] for j in range(p + 1)]
        ders = [0.0] * (p + 1)
        if derivative and p > 0:
            for j in range(p + 1):
                d = 0.0
                if j - 1 >= 0:
                    d += ndu[j - 1][p - 1] / ndu[p][j - 1]
                if j <= p - 1:
                    d -= ndu[j][p - 1] / ndu[p][j]
                ders[j] = p * d
        return span, values, ders

    def both(self, t):
        span, values, ders = self.basis(t, True)
        p = self.p
        A, dA, W, dW = (0.0, 0.0, 0.0), (0.0, 0.0, 0.0), 0.0, 0.0
        for j in range(p + 1):
            i = span - p + j
            w = self.w[i]
            A = add(A, mul(self.cp[i], values[j] * w))
            dA = add(dA, mul(self.cp[i], ders[j] * w))
            W += values[j] * w
            dW += ders[j] * w
        point = mul(A, 1 / W)
        return point, mul(sub(dA, mul(point, dW)), 1 / W)

    def point(self, t):
        return self.both(t)[0]

    def deriv(self, t):
        return self.both(t)[1]

    def param(self, p):
        best = min((self.lo + (self.hi - self.lo) * k / 400 for k in range(401)),
                   key=lambda t: norm(sub(self.point(t), p)))
        t = best
        for _ in range(50):
            point, d = self.both(t)
            step = dot(sub(point, p), d) / max(dot(d, d), 1e-300)
            t = min(self.hi, max(self.lo, t - step))
            if abs(step) < 1e-15 * max(1.0, abs(self.hi - self.lo)):
                break
        return t

    def pieces(self, a, b):
        return max(1, sum(1 for lo, hi in self.spans if hi > min(a, b) and lo < max(a, b))) * 2


# Surfaces ------------------------------------------------------------------

class Plane:
    kind = 'plane'
    poly = True

    def __init__(self, frame):
        self.f = frame
        self.v0 = 0.0

    def eval(self, u, v):
        return self.f.world(u, v, 0.0), self.f.x, self.f.y

    def uv(self, p):
        x, y, _ = self.f.local(p)
        return x, y

    def du(self, p, d):
        return dot(d, self.f.x)

    def normal(self, p):
        return self.f.z


class Revolved:
    """Shared code for surfaces whose u is the angle about the local z axis."""
    poly = False

    def du(self, p, d):
        x, y, _ = self.f.local(p)
        dx, dy, _ = self.f.local_vector(d)
        return (x * dy - y * dx) / (x * x + y * y)

    def normal(self, p):
        u, v = self.uv(p)
        _, su, sv = self.eval(u, v)
        return unit(cross(su, sv))


class Cylinder(Revolved):
    kind = 'cylinder'
    poly = True

    def __init__(self, frame, r):
        self.f, self.r, self.v0 = frame, r, 0.0

    def eval(self, u, v):
        c, s = math.cos(u), math.sin(u)
        return (self.f.world(self.r * c, self.r * s, v), self.f.world_vector(-self.r * s, self.r * c, 0.0), self.f.z)

    def uv(self, p):
        x, y, z = self.f.local(p)
        return math.atan2(y, x), z


class Cone(Revolved):
    kind = 'cone'
    poly = True

    def __init__(self, frame, r, angle):
        self.f, self.r, self.t = frame, r, math.tan(angle)
        if self.t == 0:
            raise StepError('cone with zero semi-angle')
        self.v0 = -r / self.t

    def eval(self, u, v):
        c, s = math.cos(u), math.sin(u)
        rho = self.r + v * self.t
        return (self.f.world(rho * c, rho * s, v), self.f.world_vector(-rho * s, rho * c, 0.0),
                self.f.world_vector(self.t * c, self.t * s, 1.0))

    def uv(self, p):
        x, y, z = self.f.local(p)
        return math.atan2(y, x), z


class Sphere(Revolved):
    kind = 'sphere'

    def __init__(self, frame, r):
        self.f, self.r, self.v0 = frame, r, -math.pi / 2

    def eval(self, u, v):
        cu, su, cv, sv = math.cos(u), math.sin(u), math.cos(v), math.sin(v)
        r = self.r
        return (self.f.world(r * cv * cu, r * cv * su, r * sv), self.f.world_vector(-r * cv * su, r * cv * cu, 0.0),
                self.f.world_vector(-r * sv * cu, -r * sv * su, r * cv))

    def uv(self, p):
        x, y, z = self.f.local(p)
        return math.atan2(y, x), math.asin(max(-1.0, min(1.0, z / self.r)))

    def normal(self, p):
        return unit(sub(p, self.f.o))


class Extrusion:
    """SURFACE_OF_LINEAR_EXTRUSION of a closed planar curve: S(u, v) = C(u) + v V."""
    kind = 'extrusion'
    poly = True

    def __init__(self, curve, vector):
        if not isinstance(curve, Circle):
            raise Unsupported(f'linear extrusion of a {curve.kind}')
        self.c, self.V, self.v0 = curve, vector, 0.0
        self.n = curve.f.z
        self.vn = dot(vector, self.n)
        if abs(self.vn) < 1e-12 * norm(vector):
            raise StepError('extrusion parallel to its curve plane')

    def eval(self, u, v):
        return add(self.c.point(u), mul(self.V, v)), self.c.deriv(u), self.V

    def split(self, p):
        v = dot(sub(p, self.c.f.o), self.n) / self.vn
        return sub(p, mul(self.V, v)), v

    def uv(self, p):
        q, v = self.split(p)
        return self.c.param(q), v

    def du(self, p, d):
        q, _ = self.split(p)
        dq = sub(d, mul(self.V, dot(d, self.n) / self.vn))
        x, y, _ = self.c.f.local(q)
        dx, dy, _ = self.c.f.local_vector(dq)
        a, b = (self.c.a, self.c.b) if isinstance(self.c, Ellipse) else (self.c.r, self.c.r)
        X, Y, dX, dY = x / a, y / b, dx / a, dy / b
        return (X * dY - Y * dX) / (X * X + Y * Y)

    def normal(self, p):
        u, v = self.uv(p)
        _, su, sv = self.eval(u, v)
        return unit(cross(su, sv))


class Torus(Revolved):
    kind = 'torus'

    def __init__(self, frame, major, minor):
        self.f, self.R, self.r, self.v0 = frame, major, minor, None

    def eval(self, u, v):
        cu, su, cv, sv = math.cos(u), math.sin(u), math.cos(v), math.sin(v)
        rho = self.R + self.r * cv
        return (self.f.world(rho * cu, rho * su, self.r * sv), self.f.world_vector(-rho * su, rho * cu, 0.0),
                self.f.world_vector(-self.r * sv * cu, -self.r * sv * su, self.r * cv))

    def uv(self, p):
        x, y, z = self.f.local(p)
        return math.atan2(y, x), math.atan2(z, math.hypot(x, y) - self.R)


# Topology ------------------------------------------------------------------

class Edge:
    def __init__(self, curve, start, end, same_sense, ident):
        self.curve, self.start, self.end, self.sense, self.id = curve, start, end, same_sense, ident
        self.pcurve_surfaces = []
        c = curve
        t1 = c.param(start)
        if isinstance(c, BSplineCurve) and norm(sub(start, end)) <= 1e-9 * max(1.0, norm(start)) and \
                norm(sub(c.point(c.lo), c.point(c.hi))) <= 1e-9 * max(1.0, norm(start)):
            t1, t2 = (c.lo, c.hi) if same_sense else (c.hi, c.lo)
        else:
            t2 = c.param(end)
            if c.period:
                if same_sense:
                    while t2 <= t1 + 1e-12:
                        t2 += c.period
                    while t2 - t1 > c.period + 1e-12:
                        t2 -= c.period
                else:
                    while t2 >= t1 - 1e-12:
                        t2 -= c.period
                    while t1 - t2 > c.period + 1e-12:
                        t2 += c.period
            elif (t2 - t1 > 0) != bool(same_sense):
                raise StepError(f'edge #{ident}: vertex order contradicts its sense')
        self.t1, self.t2 = t1, t2

    def direction(self):
        """+1 when the curve parameter increases from the start vertex to the end vertex."""
        return 1.0 if self.t2 >= self.t1 else -1.0

    def samples(self, count):
        return [self.curve.point(self.t1 + (self.t2 - self.t1) * k / count) for k in range(count + 1)]


class Face:
    def __init__(self, ident, surface, same_sense, loops):
        self.id, self.surface, self.sense, self.loops = ident, surface, same_sense, loops
        # An edge the face uses twice is a seam: its two uses cancel and it bounds nothing.
        uses = {}
        for loop in loops:
            for edge, _ in loop:
                uses[edge.id] = uses.get(edge.id, 0) + 1
        self.seams = {ident for ident, n in uses.items() if n > 1}

    def boundary(self):
        """(edge, forward) pairs that really bound the face."""
        return [(edge, forward) for loop in self.loops for edge, forward in loop if edge.id not in self.seams]

    def normal(self, p):
        n = self.surface.normal(p)
        return n if self.sense else mul(n, -1)


class Model:
    """The B-rep solids of one STEP file, in millimetres."""

    def __init__(self, text):
        data = parse(text)
        self.schema = data['schema']
        self.e = data['entities']
        self.length_scale, self.length_unit = self.find_length_unit()
        self.angle_scale = self.find_angle_unit()
        self.edges = {}

    def ent(self, ref):
        if not isinstance(ref, Ref) or ref.id not in self.e:
            raise StepError(f'dangling reference {ref!r}')
        return self.e[ref.id]

    def find_length_unit(self):
        units = [e for e in self.e.values() if 'LENGTH_UNIT' in e.parts]
        assigned = [self.e[r.id] for e in self.e.values() if 'GLOBAL_UNIT_ASSIGNED_CONTEXT' in e.parts
                    for r in e.parts['GLOBAL_UNIT_ASSIGNED_CONTEXT'][0] if r.id in self.e]
        assigned = [u for u in assigned if 'LENGTH_UNIT' in u.parts]
        if assigned:
            units = assigned
        if not units:
            raise StepError('no length unit')
        scales = set()
        for e in units:
            if 'SI_UNIT' in e.parts:
                prefix, name = e.parts['SI_UNIT']
                if name != Enum('METRE'):
                    raise StepError(f'length unit {name}')
                factor = {None: 1000.0, Enum('MILLI'): 1.0, Enum('CENTI'): 10.0, Enum('MICRO'): 1e-3}.get(prefix)
                if factor is None:
                    raise StepError(f'length prefix {prefix}')
                scales.add((factor, 'mm' if factor == 1.0 else f'{factor} mm'))
            elif 'CONVERSION_BASED_UNIT' in e.parts:
                label, measure = e.parts['CONVERSION_BASED_UNIT']
                m = self.ent(measure)
                value = m.parts['LENGTH_MEASURE_WITH_UNIT'][0]
                base = self.ent(m.parts['LENGTH_MEASURE_WITH_UNIT'][1])
                base_scale = {None: 1000.0, Enum('MILLI'): 1.0}[base.parts['SI_UNIT'][0]]
                scales.add((float(value.args[0]) * base_scale, str(label).lower()))
        if len(scales) != 1:
            raise StepError(f'ambiguous length units {sorted(scales)}')
        return scales.pop()

    def find_angle_unit(self):
        for e in self.e.values():
            if 'PLANE_ANGLE_UNIT' in e.parts:
                if 'SI_UNIT' in e.parts:
                    return 1.0
                if 'CONVERSION_BASED_UNIT' in e.parts:
                    label, measure = e.parts['CONVERSION_BASED_UNIT']
                    m = self.ent(measure)
                    return float(m.parts['PLANE_ANGLE_MEASURE_WITH_UNIT'][0].args[0])
        return 1.0

    def uncertainties(self):
        out = []
        for e in self.e.values():
            if e.name == 'UNCERTAINTY_MEASURE_WITH_UNIT':
                out.append(float(e.args[0].args[0] if isinstance(e.args[0], Typed) else e.args[0]) * self.length_scale)
        return out

    # geometry
    def point(self, ref):
        e = self.ent(ref)
        if e.name == 'VERTEX_POINT':
            return self.point(e.args[1])
        if e.name != 'CARTESIAN_POINT':
            raise StepError(f'#{e.id} is {e.name}, not a point')
        c = [float(x) * self.length_scale for x in e.args[1]]
        if len(c) != 3:
            raise StepError(f'#{e.id} is not a 3D point')
        return tuple(c)

    def direction(self, ref):
        e = self.ent(ref)
        if e.name != 'DIRECTION':
            raise StepError(f'#{e.id} is {e.name}, not a direction')
        return unit(tuple(float(x) for x in e.args[1]))

    def frame(self, ref):
        e = self.ent(ref)
        if e.name != 'AXIS2_PLACEMENT_3D':
            raise StepError(f'#{e.id} is {e.name}, not a placement')
        origin = self.point(e.args[1])
        z = self.direction(e.args[2]) if e.args[2] else (0.0, 0.0, 1.0)
        x = self.direction(e.args[3]) if e.args[3] else ((1.0, 0.0, 0.0) if abs(z[0]) < 0.9 else (0.0, 1.0, 0.0))
        return Frame(origin, z, x)

    def curve(self, ref):
        e = self.ent(ref)
        if e.name in ('SURFACE_CURVE', 'SEAM_CURVE'):
            return self.curve(e.args[1])
        if e.name == 'LINE':
            vector = self.ent(e.args[2])
            return Line(self.point(e.args[1]), mul(self.direction(vector.args[1]), float(vector.args[2]) * self.length_scale))
        if e.name == 'CIRCLE':
            return Circle(self.frame(e.args[1]), float(e.args[2]) * self.length_scale)
        if e.name == 'ELLIPSE':
            return Ellipse(self.frame(e.args[1]), float(e.args[2]) * self.length_scale, float(e.args[3]) * self.length_scale)
        if e.name == 'HYPERBOLA':
            return Hyperbola(self.frame(e.args[1]), float(e.args[2]) * self.length_scale, float(e.args[3]) * self.length_scale)
        if e.name == 'PARABOLA':
            return Parabola(self.frame(e.args[1]), float(e.args[2]) * self.length_scale)
        spline = e.part('B_SPLINE_CURVE_WITH_KNOTS')
        if spline is not None:
            if e.name == 'B_SPLINE_CURVE_WITH_KNOTS':
                degree, points, mults, knots = spline[1], spline[2], spline[6], spline[7]
                weights = None
            else:
                base = e.part('B_SPLINE_CURVE')
                degree, points = base[0], base[1]
                mults, knots = spline[0], spline[1]
                rational = e.part('RATIONAL_B_SPLINE_CURVE')
                weights = [float(w) for w in rational[0]] if rational else None
            expanded = [float(k) for k, m in zip(knots, mults) for _ in range(int(m))]
            return BSplineCurve(int(degree), [self.point(p) for p in points], expanded, weights)
        raise Unsupported(f'curve #{e.id} {e.name}')

    def surface(self, ref):
        e = self.ent(ref)
        s = self.length_scale
        if e.name == 'PLANE':
            return Plane(self.frame(e.args[1]))
        if e.name == 'CYLINDRICAL_SURFACE':
            return Cylinder(self.frame(e.args[1]), float(e.args[2]) * s)
        if e.name == 'CONICAL_SURFACE':
            return Cone(self.frame(e.args[1]), float(e.args[2]) * s, float(e.args[3]) * self.angle_scale)
        if e.name == 'SPHERICAL_SURFACE':
            return Sphere(self.frame(e.args[1]), float(e.args[2]) * s)
        if e.name == 'TOROIDAL_SURFACE':
            return Torus(self.frame(e.args[1]), float(e.args[2]) * s, float(e.args[3]) * s)
        if e.name == 'SURFACE_OF_LINEAR_EXTRUSION':
            vector = self.ent(e.args[2])
            return Extrusion(self.curve(e.args[1]), mul(self.direction(vector.args[1]), float(vector.args[2]) * s))
        raise Unsupported(f'surface #{e.id} {e.name}')

    def edge(self, ref):
        if ref.id in self.edges:
            return self.edges[ref.id]
        e = self.ent(ref)
        if e.name != 'EDGE_CURVE':
            raise StepError(f'#{e.id} is {e.name}, not an edge curve')
        geometry = self.ent(e.args[3])
        edge = Edge(self.curve(e.args[3]), self.point(e.args[1]), self.point(e.args[2]),
                    e.args[4] == Enum('T'), e.id)
        if geometry.name in ('SURFACE_CURVE', 'SEAM_CURVE'):
            for pc in geometry.args[2]:
                pcurve = self.ent(pc)
                if pcurve.name == 'PCURVE':
                    edge.pcurve_surfaces.append(pcurve.args[1].id)
        self.edges[ref.id] = edge
        return edge

    def face(self, ref):
        e = self.ent(ref)
        if e.name not in ('ADVANCED_FACE', 'FACE_SURFACE'):
            raise StepError(f'#{e.id} is {e.name}, not a face')
        loops = []
        for bound_ref in e.args[1]:
            bound = self.ent(bound_ref)
            if bound.name not in ('FACE_BOUND', 'FACE_OUTER_BOUND'):
                raise StepError(f'#{bound.id} is not a face bound')
            loop = self.ent(bound.args[1])
            flip = bound.args[2] == Enum('T')
            if loop.name == 'VERTEX_LOOP':
                continue
            if loop.name != 'EDGE_LOOP':
                raise StepError(f'#{loop.id} {loop.name} is not an edge loop')
            items = []
            for oriented_ref in loop.args[1]:
                oriented = self.ent(oriented_ref)
                if oriented.name != 'ORIENTED_EDGE':
                    raise StepError(f'#{oriented.id} is not an oriented edge')
                forward = (oriented.args[4] == Enum('T')) == flip
                items.append((self.edge(oriented.args[3]), forward))
            if not flip:
                items.reverse()
            loops.append(items)
        return Face(e.id, self.surface(e.args[2]), e.args[3] == Enum('T'), loops)

    def solids(self):
        """Every solid a shape representation holds, with its shells as (face list, orientation sign)."""
        out = []
        held = {r.id for e in self.e.values() if e.name in ('ADVANCED_BREP_SHAPE_REPRESENTATION', 'MANIFOLD_SURFACE_SHAPE_REPRESENTATION', 'SHAPE_REPRESENTATION')
                for r in e.args[1] if isinstance(r, Ref)}
        candidates = [e for e in sorted(self.e.values(), key=lambda e: e.id) if e.name in ('MANIFOLD_SOLID_BREP', 'BREP_WITH_VOIDS')]
        if any(e.id in held for e in candidates):
            candidates = [e for e in candidates if e.id in held]
        for e in candidates:
            if e.name == 'MANIFOLD_SOLID_BREP':
                out.append({'id': e.id, 'shells': [(self.shell(e.args[1]), 1)]})
            elif e.name == 'BREP_WITH_VOIDS':
                shells = [(self.shell(e.args[1]), 1)]
                for void in e.args[2]:
                    v = self.ent(void)
                    if v.name != 'ORIENTED_CLOSED_SHELL':
                        raise StepError(f'void #{v.id} is {v.name}')
                    shells.append((self.shell(v.args[2]), 1 if v.args[3] == Enum('T') else -1))
                out.append({'id': e.id, 'shells': shells, 'voids': len(e.args[2])})
        return out

    def shell(self, ref):
        e = self.ent(ref)
        if e.name not in ('CLOSED_SHELL', 'OPEN_SHELL'):
            raise StepError(f'#{e.id} is {e.name}, not a shell')
        return {'id': e.id, 'closed': e.name == 'CLOSED_SHELL', 'faces': [self.face(f) for f in e.args[1]]}


# Integration -----------------------------------------------------------------

FLUX_TERMS = (
    # (integrand of position x, normal component index, name)
    (lambda x: x[0], 0, 'v0'), (lambda x: x[1], 1, 'v1'), (lambda x: x[2], 2, 'v2'),
    (lambda x: x[0] * x[0] / 2, 0, 'mx'), (lambda x: x[1] * x[1] / 2, 1, 'my'), (lambda x: x[2] * x[2] / 2, 2, 'mz'),
    (lambda x: x[0] ** 3 / 3, 0, 'xx'), (lambda x: x[1] ** 3 / 3, 1, 'yy'), (lambda x: x[2] ** 3 / 3, 2, 'zz'),
    (lambda x: x[0] * x[0] * x[1] / 2, 0, 'xy'), (lambda x: x[0] * x[0] * x[2] / 2, 0, 'xz'), (lambda x: x[1] * x[1] * x[2] / 2, 1, 'yz'),
    (lambda x: 1.0, 0, 'n0'), (lambda x: 1.0, 1, 'n1'), (lambda x: 1.0, 2, 'n2'),
)
NAMES = [name for _, _, name in FLUX_TERMS] + ['area']


def integrand(surface, u, v, origin):
    point, su, sv = surface.eval(u, v)
    n = cross(su, sv)
    x = sub(point, origin)
    values = [f(x) * n[i] for f, i, _ in FLUX_TERMS]
    values.append(norm(n))
    return values


def antiderivative(surface, u, v, v0, origin, n):
    """H(u, v): the integral of the integrand in v from v0 to v."""
    if v == v0:
        return [0.0] * len(NAMES)
    pieces = 1 if surface.poly else max(1, math.ceil(abs(v - v0) / (math.pi / 4)))
    return integrate(lambda s: integrand(surface, u, s, origin), v0, v, n, pieces)


def area_full(surface):
    if surface.kind == 'sphere':
        return 4 * math.pi * surface.r ** 2
    if surface.kind == 'torus':
        return 4 * math.pi ** 2 * surface.R * surface.r
    return None


def loop_integral(face, origin, v0, n_inner, n_edge, resolution):
    surface = face.surface
    total = [0.0] * len(NAMES)
    for edge, forward in face.boundary():
        a, b = (edge.t1, edge.t2) if forward else (edge.t2, edge.t1)
        pieces = edge.curve.pieces(a, b) * resolution

        def along(t, edge=edge):
            p = edge.curve.point(t)
            u, v = surface.uv(p)
            if surface.kind == 'torus':
                v = v0 + ((v - v0) % TAU)
            du = surface.du(p, edge.curve.deriv(t))
            h = antiderivative(surface, u, v, v0, origin, n_inner)
            return [-x * du for x in h]

        part = integrate(along, a, b, n_edge, pieces)
        total = [x + y for x, y in zip(total, part)]
    return total


def chart(face):
    """How Green's theorem and the point-in-face rays are set up on this face, decided once.

    Spheres: v0 is the south pole, and the north pole is in the face exactly
    when adding its term turns the face's area into one between zero and the
    whole sphere. Tori: v0 is the middle of a gap in the boundary's v values
    whose circle misses the face, again told apart by the area.
    """
    if getattr(face, '_chart', None) is not None:
        return face._chart
    s = face.surface
    origin = (0.0, 0.0, 0.0)
    sign = 1 if face.sense else -1
    out = {'v0': s.v0, 'north': False}
    if not face.boundary():
        out['full'] = True
    elif s.kind == 'sphere':
        base = sign * loop_integral(face, origin, s.v0, 10, 10, 1)[-1]
        top = 4 * math.pi * s.r ** 2
        candidates = [(base, False), (base + top, True)]
        valid = [north for area, north in candidates if 0 < area <= top * (1 + 1e-9)]
        if len(valid) != 1:
            raise Unsupported(f'face #{face.id}: cannot tell whether the sphere face holds its pole')
        out['north'] = valid[0]
    elif s.kind == 'torus':
        values = sorted({s.uv(p)[1] % TAU for edge, _ in face.boundary() for p in edge.samples(32)})
        gaps = sorted((((values[(i + 1) % len(values)] - values[i]) % TAU) or TAU, values[i]) for i in range(len(values)))
        full = area_full(s)
        choice = None
        for width, start in reversed(gaps):
            if width < 1e-6:
                break
            v0 = (start + width / 2) % TAU
            area = sign * loop_integral(face, origin, v0, 10, 10, 1)[-1]
            if 0 < area <= full * (1 + 1e-9):
                choice = v0
                break
        if choice is None:
            raise Unsupported(f'face #{face.id}: torus face wraps in both directions')
        out['v0'] = choice
    face._chart = out
    return out


def face_integrals(face, origin, resolution=1):
    surface = face.surface
    n_inner = 6 if surface.poly else 10
    n_edge = 10
    info = chart(face)
    if info.get('full'):
        if surface.kind not in ('sphere', 'torus'):
            raise StepError(f'face #{face.id}: an unbounded {surface.kind}')
        lo, hi = (-math.pi / 2, math.pi / 2) if surface.kind == 'sphere' else (0.0, TAU)
        total = integrate(lambda u: integrate(lambda v: integrand(surface, u, v, origin), lo, hi, n_inner, 8 * resolution),
                          0.0, TAU, n_edge, 8 * resolution)
        # The flux terms follow the face normal; the area does not.
        return [x if face.sense or name == 'area' else -x for x, name in zip(total, NAMES)]
    v0 = info['v0']
    total = loop_integral(face, origin, v0, n_inner, n_edge, resolution)
    if info['north']:
        top = integrate(lambda u: antiderivative(surface, u, math.pi / 2, v0, origin, n_inner), 0.0, TAU, n_edge, 8 * resolution)
        sign = 1 if face.sense else -1
        total = [x + sign * y for x, y in zip(total, top)]
    # The loop integral gives sense times the parameter-space integral. That
    # sense cancels for the flux terms, whose normal carries it too, but the
    # area integrand is unsigned.
    if not face.sense:
        total[-1] = -total[-1]
    return total


PERIODIC_U = ('cylinder', 'cone', 'sphere', 'torus', 'extrusion')


def wrap(x, period):
    if period is None:
        return x
    return (x + period / 2) % period - period / 2


def contains(face, p, samples=64):
    """Whether a point on the face's surface lies inside its trims.

    Count where the boundary crosses the parameter line u = u(p), from v(p)
    towards a place known to be outside the face: v = +infinity on planes,
    cylinders, cones and extrusions, the circle v = v0 on a torus, and the
    north pole on a sphere, whose own membership the chart records. Seam
    edges bound nothing and are skipped. Use it for points with clearance
    from the boundary.
    """
    boundary = face.boundary()
    if not boundary:
        return True
    s = face.surface
    info = chart(face)
    up, vp = s.uv(p)
    pu = TAU if s.kind in PERIODIC_U else None
    if s.kind == 'torus':
        span = (info['v0'] - vp) % TAU
    elif s.kind == 'sphere':
        span = math.pi / 2 - vp
    else:
        span = math.inf
    crossings = 0
    for edge, _ in boundary:
        pts = [s.uv(q) for q in edge.samples(samples)]
        for (ua, va), (ub, vb) in zip(pts, pts[1:]):
            da, db = wrap(ua - up, pu), wrap(ub - up, pu)
            if (da > 0) == (db > 0) or (pu is not None and abs(da - db) > math.pi):
                continue
            if s.kind == 'torus':
                va, vb = (va - vp) % TAU, (vb - vp) % TAU
                if abs(va - vb) > math.pi:
                    continue
            else:
                va, vb = va - vp, vb - vp
            vc = va + (vb - va) * da / (da - db)
            if 0 < vc < span:
                crossings += 1
    end_inside = info['north'] if s.kind == 'sphere' else False
    return (crossings % 2 == 1) != end_inside


def solid_properties(model, solid, resolution=1, origin=(0.0, 0.0, 0.0)):
    """The flux integrals of one solid, with first and second moments about origin."""
    totals = [0.0] * len(NAMES)
    for shell, sign in solid['shells']:
        for face in shell['faces']:
            values = face_integrals(face, origin, resolution)
            totals = [t + (sign * x if name != 'area' else x) for t, x, name in zip(totals, values, NAMES)]
    return dict(zip(NAMES, totals))


def mass_properties(model, resolution=1):
    """Aggregate properties over every solid, about the aggregate centroid."""
    solids = model.solids()
    if not solids:
        raise StepError('no solids')
    # Moments about a point among the vertices, so that a part far from the
    # world origin does not lose its inertia to cancellation.
    corners = [edge.start for solid in solids for shell, _ in solid['shells'] for face in shell['faces']
               for loop in face.loops for edge, _ in loop]
    origin = tuple(sum(p[i] for p in corners) / len(corners) for i in range(3)) if corners else (0.0, 0.0, 0.0)
    sums = None
    for solid in solids:
        values = solid_properties(model, solid, resolution, origin)
        sums = values if sums is None else {k: sums[k] + values[k] for k in sums}
    return finish(sums, origin)


def finish(s, origin=(0.0, 0.0, 0.0)):
    volume = (s['v0'] + s['v1'] + s['v2']) / 3
    c = (s['mx'] / volume, s['my'] / volume, s['mz'] / volume) if volume else (0.0, 0.0, 0.0)
    xx, yy, zz = s['xx'] - volume * c[0] ** 2, s['yy'] - volume * c[1] ** 2, s['zz'] - volume * c[2] ** 2
    xy, xz, yz = s['xy'] - volume * c[0] * c[1], s['xz'] - volume * c[0] * c[2], s['yz'] - volume * c[1] * c[2]
    inertia = [[yy + zz, -xy, -xz], [-xy, xx + zz, -yz], [-xz, -yz, xx + yy]]
    spread = max(abs(s['v0'] - volume), abs(s['v1'] - volume), abs(s['v2'] - volume))
    return {'volume': volume, 'area': s['area'], 'centroid': [c[i] + origin[i] for i in range(3)], 'inertia': inertia,
            'closure': [s['n0'], s['n1'], s['n2']], 'volume_spread': spread}


def properties_with_error(model):
    """Integrate at two resolutions; the larger difference is the quadrature error."""
    coarse = mass_properties(model, 1)
    fine = mass_properties(model, 2)
    return fine, coarse
