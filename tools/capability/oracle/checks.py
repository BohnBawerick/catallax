"""Checks that compare a kernel's answer with frozen truth.

Each function returns one check record: name, verdict (pass, fail or
indeterminate), units, method, whether the method certifies its claim, the
expected and actual values, the largest error and the budget. Nothing here
calls the kernel; the inputs are the kernel's manifest and files.
"""
import math
import random

from . import brep, solids
from .part21 import Enum, Part21Error


def record(name, verdict, units, method, certified, **facts):
    out = {'name': name, 'verdict': verdict, 'units': units, 'method': method, 'certified': certified}
    out.update(facts)
    return out


def indeterminate(name, units, method, why):
    return record(name, 'indeterminate', units, method, False, detail=why)


def budgets(truth, L, area_bound, file_tolerance):
    """The tolerance contract's budgets for a truth at length scale L, plus
    the file's declared curve tolerance for values read back from STEP."""
    V = abs(truth['volume'])
    I = max(abs(x) for row in truth['inertia'] for x in row)
    A = truth.get('area', area_bound)
    t = file_tolerance
    b = {'volume': max(1e-10 * L ** 3, 1e-8 * V), 'area': max(1e-10 * L ** 2, 1e-8 * A),
         'length': 1e-6 * max(1.0, L / 10), 'inertia': max(1e-10 * L ** 5, 1e-8 * I)}
    b.update(step_volume=b['volume'] + 2 * A * t, step_area=b['area'] + 20 * A * t / L,
             step_length=b['length'] + 4 * A * t * L / V, step_inertia=b['inertia'] + 4 * A * t * L ** 3)
    return b


def within(actual, expected, budget):
    return abs(actual - expected) <= budget


def interval(bound):
    return float(bound['lo']), float(bound['hi'])


# Kernel manifest checks ---------------------------------------------------------

def kernel_properties(manifest, truth, budgets):
    """The kernel's own enclosures against the truth: each true value must lie in lo..hi widened by its budget."""
    props = manifest.get('properties') or {}
    worst, failures, missing = 0.0, [], []
    pairs = []
    if 'volume' in truth:
        pairs.append(('volume', props.get('volume'), truth['volume'], budgets['volume']))
    if 'area' in truth:
        pairs.append(('area', props.get('area'), truth['area'], budgets['area']))
    if 'centroid' in truth:
        for i in range(3):
            pairs.append((f'centroid[{i}]', (props.get('centroid') or [None] * 3)[i], truth['centroid'][i], budgets['length']))
    if 'inertia' in truth:
        for i in range(3):
            for j in range(3):
                row = (props.get('inertia') or [[None] * 3] * 3)[i]
                pairs.append((f'inertia[{i}][{j}]', row[j], truth['inertia'][i][j], budgets['inertia']))
    for name, bound, expected, budget in pairs:
        if bound is None:
            missing.append(name)
            continue
        lo, hi = interval(bound)
        error = max(lo - expected, expected - hi, 0.0)
        worst = max(worst, error / budget if budget else error)
        if error > budget:
            failures.append(f'{name}: [{lo!r}, {hi!r}] misses {expected!r} by {error:.3e} (budget {budget:.1e})')
    if missing:
        return record('kernel-properties', 'indeterminate', 'mm', 'closed-form', True, detail='not reported: ' + ', '.join(missing))
    return record('kernel-properties', 'fail' if failures else 'pass', 'mm', 'closed-form', True,
                  worst_error_over_budget=worst, failures=failures[:8])


def kernel_topology(manifest, expected):
    result = manifest.get('result') or {}
    diffs = {k: [v, result.get(k)] for k, v in expected.items() if result.get(k) != v}
    return record('kernel-topology', 'fail' if diffs else 'pass', 'count', 'derived-count', True,
                  expected=expected, differences=diffs)


# STEP file checks -----------------------------------------------------------------

def load(text):
    try:
        return brep.Model(text), None
    except brep.Unsupported as error:
        return None, ('indeterminate', str(error))
    except (brep.StepError, Part21Error, KeyError, IndexError, TypeError, ValueError, ZeroDivisionError) as error:
        return None, ('fail', f'{type(error).__name__}: {error}')


def step_structure(model, expect):
    """Units, solid and void counts, closed shells, recorded tolerance and the seam contract."""
    problems = []
    if model.length_unit != 'mm' or model.length_scale != 1.0:
        problems.append(f'length unit {model.length_unit} (expected mm)')
    solid_list = model.solids()
    if 'solids' in expect and len(solid_list) != expect['solids']:
        problems.append(f"{len(solid_list)} solids, expected {expect['solids']}")
    voids = sum(solid.get('voids', 0) for solid in solid_list)
    if 'voids' in expect and voids != expect['voids']:
        problems.append(f"{voids} voids, expected {expect['voids']}")
    for solid in solid_list:
        for shell, _ in solid['shells']:
            if not shell['closed']:
                problems.append(f"shell #{shell['id']} is open")
    tolerances = model.uncertainties()
    limit = expect.get('max_uncertainty_mm')
    if limit is not None and (not tolerances or max(tolerances) > limit):
        problems.append(f'recorded uncertainty {tolerances} above {limit}')
    if expect.get('seams_required'):
        gaps = pcurve_gaps(model, solid_list)
        if gaps:
            problems.append(f'{len(gaps)} edge uses on curved faces lack a pcurve, first {gaps[:3]}')
    return record('step-structure', 'fail' if problems else 'pass', 'count', 'file-structure', True,
                  problems=problems, solids=len(solid_list), voids=voids)


def pcurve_gaps(model, solid_list):
    gaps = []
    for solid in solid_list:
        for shell, _ in solid['shells']:
            for face in shell['faces']:
                if face.surface.kind == 'plane':
                    continue
                surface_id = model.e[face.id].args[2].id
                for loop in face.loops:
                    for edge, _ in loop:
                        if surface_id not in edge.pcurve_surfaces:
                            gaps.append((face.id, edge.id))
    return gaps


def step_mass(model, truth, budgets):
    """Properties integrated from the file's exact faces against the truth."""
    try:
        fine, coarse = brep.properties_with_error(model)
    except brep.Unsupported as error:
        return indeterminate('step-mass', 'mm', 'boundary-quadrature', str(error))
    failures, worst = [], 0.0
    quadrature = abs(fine['volume'] - coarse['volume'])

    def compare(name, actual, expected, budget):
        nonlocal worst
        error = abs(actual - expected)
        worst = max(worst, error / budget)
        if error > budget:
            failures.append(f'{name}: {actual!r} against {expected!r}, error {error:.3e} > {budget:.1e}')

    if 'volume' in truth:
        compare('volume', fine['volume'], truth['volume'], budgets['step_volume'])
    if 'area' in truth:
        compare('area', fine['area'], truth['area'], budgets['step_area'])
    if 'centroid' in truth:
        for i in range(3):
            compare(f'centroid[{i}]', fine['centroid'][i], truth['centroid'][i], budgets['step_length'])
    if 'inertia' in truth:
        for i in range(3):
            for j in range(3):
                compare(f'inertia[{i}][{j}]', fine['inertia'][i][j], truth['inertia'][i][j], budgets['step_inertia'])
    if quadrature > budgets['step_volume'] / 10:
        return indeterminate('step-mass', 'mm', 'boundary-quadrature', f'quadrature not converged: {quadrature:.3e}')
    return record('step-mass', 'fail' if failures else 'pass', 'mm', 'boundary-quadrature', False,
                  failures=failures[:8], worst_error_over_budget=worst, quadrature_error=quadrature,
                  volume=fine['volume'], area=fine['area'], centroid=fine['centroid'])


def step_closure(model, scale):
    """A closed, consistently oriented boundary has zero total vector area and equal x, y and z volume fluxes."""
    try:
        props = brep.mass_properties(model, 1)
    except brep.Unsupported as error:
        return indeterminate('step-closure', 'mm', 'boundary-quadrature', str(error))
    closure = max(abs(x) for x in props['closure'])
    spread = props['volume_spread']
    ok = closure <= 1e-9 * scale ** 2 and spread <= 1e-9 * scale ** 3 and props['volume'] > 0
    return record('step-closure', 'pass' if ok else 'fail', 'mm', 'boundary-quadrature', False,
                  vector_area=closure, flux_spread=spread, volume=props['volume'])


def faces_of(model):
    for solid in model.solids():
        for shell, sign in solid['shells']:
            for face in shell['faces']:
                yield face, sign


def face_witnesses(face, sign, scale):
    """Points just inside one face, beside the middle of its longest boundary edge, with the outward normal."""
    if not face.loops:
        u, v = 0.3, 0.2
        p = face.surface.eval(u, v)[0]
        return [(p, brep.mul(face.normal(p), sign))]
    out = []
    for loop in face.loops[:2]:
        edge, forward = max(loop, key=lambda item: brep.norm(brep.sub(item[0].start, item[0].end)) or abs(item[0].t2 - item[0].t1))
        t = (edge.t1 + edge.t2) / 2
        q = edge.curve.point(t)
        tangent = brep.mul(brep.unit(edge.curve.deriv(t)), edge.direction() * (1 if forward else -1))
        n = face.normal(q)
        inward = brep.unit(brep.cross(n, tangent))
        p = brep.add(q, brep.mul(inward, 2e-3 * scale))
        u, v = face.surface.uv(p)
        p = face.surface.eval(u, v)[0]
        out.append((p, brep.mul(face.normal(p), sign)))
    return out


def step_orientation(model, shape, scale):
    """Beside every face, a point just outside along the outward normal must be outside the true solid and one just inside must be in it."""
    delta = 2e-5 * scale
    failures, tested = [], 0
    try:
        for face, sign in faces_of(model):
            for p, n in face_witnesses(face, sign, scale):
                tested += 1
                outside = brep.add(p, brep.mul(n, delta))
                inside = brep.sub(p, brep.mul(n, delta))
                if shape.contains(outside) or not shape.contains(inside):
                    failures.append({'face': face.id, 'point': list(p), 'normal': list(n),
                                     'outside_in_truth': shape.contains(outside), 'inside_in_truth': shape.contains(inside)})
    except brep.Unsupported as error:
        return indeterminate('step-orientation', 'mm', 'membership-witness', str(error))
    return record('step-orientation', 'fail' if failures else 'pass', 'mm', 'membership-witness', False,
                  tested=tested, failures=failures[:6])


# Ray casting ----------------------------------------------------------------------

def ray_hits(surface, p, d, far):
    f = surface.f if hasattr(surface, 'f') else None
    if surface.kind == 'plane':
        denom = brep.dot(d, f.z)
        if abs(denom) < 1e-12:
            return []
        return [brep.dot(brep.sub(f.o, p), f.z) / denom]
    if surface.kind in ('cylinder', 'cone', 'sphere'):
        lp, ld = f.local(p), f.local_vector(d)
        if surface.kind == 'cylinder':
            a = ld[0] ** 2 + ld[1] ** 2
            b = 2 * (lp[0] * ld[0] + lp[1] * ld[1])
            c = lp[0] ** 2 + lp[1] ** 2 - surface.r ** 2
        elif surface.kind == 'sphere':
            a = brep.dot(ld, ld)
            b = 2 * brep.dot(lp, ld)
            c = brep.dot(lp, lp) - surface.r ** 2
        else:
            k = surface.t
            a = ld[0] ** 2 + ld[1] ** 2 - (k * ld[2]) ** 2
            b = 2 * (lp[0] * ld[0] + lp[1] * ld[1] - (surface.r + k * lp[2]) * k * ld[2])
            c = lp[0] ** 2 + lp[1] ** 2 - (surface.r + k * lp[2]) ** 2
        roots = quadratic(a, b, c)
        if surface.kind == 'cone':
            roots = [t for t in roots if surface.r + surface.t * (lp[2] + t * ld[2]) >= 0]
        return roots
    if surface.kind == 'extrusion':
        if abs(abs(brep.dot(brep.unit(surface.V), surface.n)) - 1) > 1e-12:
            raise brep.Unsupported('oblique linear extrusion')
        c = surface.c
        a_, b_ = (c.a, c.b) if hasattr(c, 'a') else (c.r, c.r)
        lp, ld = c.f.local(p), c.f.local_vector(d)
        return quadratic((ld[0] / a_) ** 2 + (ld[1] / b_) ** 2, 2 * (lp[0] * ld[0] / a_ ** 2 + lp[1] * ld[1] / b_ ** 2),
                         (lp[0] / a_) ** 2 + (lp[1] / b_) ** 2 - 1)
    if surface.kind == 'torus':
        lp, ld = f.local(p), f.local_vector(d)
        R, r = surface.R, surface.r

        def g(t):
            q = [lp[i] + t * ld[i] for i in range(3)]
            s = q[0] ** 2 + q[1] ** 2 + q[2] ** 2 + R * R - r * r
            return s * s - 4 * R * R * (q[0] ** 2 + q[1] ** 2)
        steps = 4000
        roots, prev_t, prev = [], 0.0, g(0.0)
        for k in range(1, steps + 1):
            t = far * k / steps
            value = g(t)
            if (value > 0) != (prev > 0):
                lo, hi = prev_t, t
                for _ in range(80):
                    mid = (lo + hi) / 2
                    if (g(mid) > 0) == (prev > 0):
                        lo = mid
                    else:
                        hi = mid
                roots.append((lo + hi) / 2)
            prev_t, prev = t, value
        return roots
    raise brep.Unsupported(f'ray against {surface.kind}')


def quadratic(a, b, c):
    if abs(a) < 1e-300:
        return [] if abs(b) < 1e-300 else [-c / b]
    disc = b * b - 4 * a * c
    if disc < 0:
        return []
    s = math.sqrt(disc)
    q = -0.5 * (b + math.copysign(s, b))
    roots = [q / a]
    if q != 0:
        roots.append(c / q)
    return roots


def boundary_distance(face, p, samples=96):
    best = math.inf
    for edge, _ in face.boundary():
        for q in edge.samples(samples):
            best = min(best, brep.norm(brep.sub(p, q)))
    return best


def classify(model, p, scale, rng, tries=6):
    """Inside or outside the file's solids by ray parity, or None when every ray grazed something."""
    faces = list(faces_of(model))
    far = 4 * scale + max(brep.norm(brep.sub(p, face.surface.f.o)) if hasattr(face.surface, 'f') else 0 for face, _ in faces)
    for _ in range(tries):
        d = brep.unit((rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1)))
        hits, clean = 0, True
        for face, _ in faces:
            for t in ray_hits(face.surface, p, d, far):
                if t <= 1e-9 * scale:
                    continue
                h = brep.add(p, brep.mul(d, t))
                n = face.surface.normal(h)
                if abs(brep.dot(n, d)) < 1e-3 or boundary_distance(face, h) < 1e-3 * scale:
                    clean = False
                    break
                if brep.contains(face, h):
                    hits += 1
            if not clean:
                break
        if clean:
            return hits % 2 == 1
    return None


def step_containment(model, points, shape, scale, seed):
    """Classify witness points against the file's solids by ray parity; the truth says where each lies."""
    rng = random.Random(seed)
    failures, unresolved = [], 0
    try:
        for p in points:
            p = tuple(p)
            got = classify(model, p, scale, rng)
            want = shape.contains(p)
            if got is None:
                unresolved += 1
            elif got != want:
                failures.append({'point': list(p), 'truth': 'in' if want else 'out', 'file': 'in' if got else 'out'})
    except brep.Unsupported as error:
        return indeterminate('step-containment', 'mm', 'ray-parity', str(error))
    if failures:
        return record('step-containment', 'fail', 'mm', 'ray-parity', False, failures=failures[:6], tested=len(points))
    if unresolved:
        return indeterminate('step-containment', 'mm', 'ray-parity', f'{unresolved} of {len(points)} points grazed every ray')
    return record('step-containment', 'pass', 'mm', 'ray-parity', False, tested=len(points))
