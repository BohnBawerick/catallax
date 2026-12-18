"""Volume of a two-section recipe loft from its definition, without Catallax.

Usage: python3 loft_volume.py RECIPE LOFT_STEP_ID [--between Z0 Z1]

The loft must have two sections of one loop each, on planes parallel to z = 0,
with line, arc and circle segments. RECIPE 4.12 gives the correspondence: each
of a loop's m segments takes [j/m, (j+1)/m] of the common parameter u, an arc
of angle phi is split into ceil(|phi|/90 degrees) equal rational quadratic
spans with middle weight cos(span/2), and a full circle starts at angle 0 with
four quarter spans. The side is S(u, v) = (1 - v) C0(u) + v C1(u). By the
divergence theorem with F = (x, y, 0) / 2 the caps contribute nothing, so

    V = (h1 - h0) / 2 * | int_0^1 int_0^1 (x y_u - y x_u) du dv |.

With --between, only the slab of the loft between the planes z = Z0 and
z = Z1 is measured. Its caps are horizontal too, so the same integral over the
matching range of v gives its volume. A subtraction of one loft from another
that cuts through both caps of the tool is the difference of such volumes.

Every chart is smooth between the union of both loops' breakpoints, so
Gauss-Legendre quadrature on each such interval converges geometrically. The
script prints the volume at three orders; their agreement bounds the error.
"""

import json
import math
import sys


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
    return nodes, weights


def arc_charts(centre, start, end, turn, full=False):
    cx, cy = centre
    a0 = math.atan2(start[1] - cy, start[0] - cx)
    a1 = math.atan2(end[1] - cy, end[0] - cx)
    if full:
        sweep = 2 * math.pi
    elif turn == "ccw":
        sweep = (a1 - a0) % (2 * math.pi)
    else:
        sweep = -((a0 - a1) % (2 * math.pi))
    radius = math.hypot(start[0] - cx, start[1] - cy)
    spans = math.ceil(abs(sweep) / (math.pi / 2) - 1e-12)
    charts = []
    for k in range(spans):
        b0 = a0 + sweep * k / spans
        b1 = a0 + sweep * (k + 1) / spans
        half = (b1 - b0) / 2
        middle = radius / math.cos(half)
        charts.append(
            (
                (cx + radius * math.cos(b0), cy + radius * math.sin(b0)),
                (cx + middle * math.cos(b0 + half), cy + middle * math.sin(b0 + half)),
                (cx + radius * math.cos(b1), cy + radius * math.sin(b1)),
                math.cos(half),
            )
        )
    return charts


def loop_charts(loop):
    """Each segment's charts, in stored order from the loop's first segment."""
    last = loop[-1]
    current = None if last["kind"] == "circle" else tuple(float(x) for x in last["to"])
    segments = []
    for segment in loop:
        kind = segment["kind"]
        if kind == "line":
            to = tuple(float(x) for x in segment["to"])
            segments.append([(current, None, to, None)])
            current = to
        elif kind == "arc":
            to = tuple(float(x) for x in segment["to"])
            centre = tuple(float(x) for x in segment["centre"])
            segments.append(arc_charts(centre, current, to, segment["turn"]))
            current = to
        elif kind == "circle":
            centre = tuple(float(x) for x in segment["centre"])
            start = (centre[0] + float(segment["radius"]), centre[1])
            segments.append(arc_charts(centre, start, start, "ccw", full=True))
        else:
            raise SystemExit(f"unsupported segment kind {kind}")
    return segments


def evaluate(segments, u):
    """Position and u derivative of a loop at u in [0, 1)."""
    m = len(segments)
    j = min(int(u * m), m - 1)
    charts = segments[j]
    n = len(charts)
    local = u * m - j
    k = min(int(local * n), n - 1)
    t = local * n - k
    scale = m * n
    p0, p1, p2, weight = charts[k]
    if p1 is None:
        return (
            (p0[0] + t * (p2[0] - p0[0]), p0[1] + t * (p2[1] - p0[1])),
            ((p2[0] - p0[0]) * scale, (p2[1] - p0[1]) * scale),
        )
    basis = ((1 - t) ** 2, 2 * t * (1 - t), t * t)
    slope = (-2 * (1 - t), 2 - 4 * t, 2 * t)
    weights = (1.0, weight, 1.0)
    w = sum(b * c for b, c in zip(basis, weights))
    dw = sum(b * c for b, c in zip(slope, weights))
    position, derivative = [], []
    for axis in range(2):
        numerator = sum(b * c * p[axis] for b, c, p in zip(basis, weights, (p0, p1, p2)))
        rate = sum(b * c * p[axis] for b, c, p in zip(slope, weights, (p0, p1, p2)))
        position.append(numerator / w)
        derivative.append((rate * w - numerator * dw) / (w * w) * scale)
    return position, derivative


def breaks(segments):
    m = len(segments)
    return {(j + k / len(charts)) / m for j, charts in enumerate(segments) for k in range(len(charts) + 1)}


def volume(recipe, loft_id, order, between=None):
    steps = {step["id"]: step for step in recipe["steps"]}
    sections = []
    for section in steps[loft_id]["sections"]:
        sketch = steps[section["profile"]]
        if len(sketch["loops"]) != 1 or sketch["plane"]["rotation"] != ["1", "0", "0", "0"]:
            raise SystemExit("one loop per section, on a plane parallel to z = 0")
        loop = sketch["loops"][0]
        first = [segment["id"] for segment in loop].index(section["start"][0])
        sections.append((loop_charts(loop[first:] + loop[:first]), float(sketch["plane"]["translation"][2])))
    if len(sections) != 2:
        raise SystemExit("two sections only")
    (c0, h0), (c1, h1) = sections
    v0, v1 = (0.0, 1.0) if between is None else ((z - h0) / (h1 - h0) for z in between)
    if not 0.0 <= v0 <= v1 <= 1.0:
        raise SystemExit("the slab must lie between the loft's sections")
    cuts = sorted(breaks(c0) | breaks(c1))
    nodes, weights = gauss(order)
    total = 0.0
    for lo, hi in zip(cuts, cuts[1:]):
        for x, wx in zip(nodes, weights):
            u = lo + (hi - lo) * (x + 1) / 2
            q0, d0 = evaluate(c0, u)
            q1, d1 = evaluate(c1, u)
            # The integrand is quadratic in v; Simpson's rule on [v0, v1] is exact.
            for v, wv in ((v0, 1 / 6), ((v0 + v1) / 2, 4 / 6), (v1, 1 / 6)):
                x_ = (1 - v) * q0[0] + v * q1[0]
                y_ = (1 - v) * q0[1] + v * q1[1]
                dx = (1 - v) * d0[0] + v * d1[0]
                dy = (1 - v) * d0[1] + v * d1[1]
                total += wx * (hi - lo) / 2 * wv * (v1 - v0) * (x_ * dy - y_ * dx)
    return abs(total) * (h1 - h0) / 2


if __name__ == "__main__":
    if len(sys.argv) == 6 and sys.argv[3] == "--between":
        between = (float(sys.argv[4]), float(sys.argv[5]))
    elif len(sys.argv) == 3:
        between = None
    else:
        raise SystemExit(__doc__)
    with open(sys.argv[1]) as handle:
        recipe = json.load(handle)
    for order in (20, 40, 80):
        print(f"order {order}: {volume(recipe, sys.argv[2], order, between):.12f}")
