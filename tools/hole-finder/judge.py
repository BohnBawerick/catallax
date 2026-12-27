#!/usr/bin/env python3
"""Judge the round holes a finder reports in STEP files.

OpenCASCADE reads each file and gives the solids. The rule for a hole is this
script's own and looks at the material, not at which faces meet: a round face
is only where to look. About its axis and at its radius the solid is asked at
points. It is a hole when, taken over its length,

- just inside the radius is free and just outside is material, in every
  direction but a gap of less than half a turn,
- nothing stands inside it for at least half of the length, and
- past one end the way in is free.

Usage: judge.py FOUND.jsonl [--truth KNOWN.jsonl] [--save KNOWN.jsonl] [--label NAME]
                [--out ROWS.jsonl] [--jobs N]

With --truth the holes are read from a file, such as make_parts.py writes, and
nothing is judged. --save writes what was judged as such a file.
FOUND.jsonl is what the find_holes example prints. Install cadquery-ocp.
"""
import argparse
import json
import math
from multiprocessing import Pool
import signal
import sys

from OCP.BRep import BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Surface
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
from OCP.GeomAbs import GeomAbs_Cone, GeomAbs_Cylinder, GeomAbs_Plane, GeomAbs_Sphere, GeomAbs_Torus
from OCP.IFSelect import IFSelect_RetDone
from OCP.STEPControl import STEPControl_Reader
from OCP.ShapeAnalysis import ShapeAnalysis_CanonicalRecognition
from OCP.Standard import Standard_NullObject
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_IN, TopAbs_OUT, TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer
from OCP.TopLoc import TopLoc_Location
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Cone, gp_Cylinder, gp_Pnt

# Builds of the bindings name the static casts differently.
AS_EDGE = getattr(TopoDS, 'Edge_s', None) or TopoDS.Edge
AS_FACE = getattr(TopoDS, 'Face_s', None) or TopoDS.Face
IS_POINT = getattr(BRep_Tool, 'Degenerated_s', None) or BRep_Tool.Degenerated

AROUND = 24
LEVELS = 7
# How far to each side of the radius to ask, as a share of it. A slot's flats
# still look round for a little past its end, and less so the nearer this is.
STEP = 0.005
SECONDS = 120


def add(a, b, by=1.0):
    return tuple(x + by * y for x, y in zip(a, b))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def unit(a):
    size = math.sqrt(dot(a, a))
    return tuple(x / size for x in a)


def xyz(p):
    return (p.X(), p.Y(), p.Z())


def explore(shape, kind):
    walk = TopExp_Explorer(shape, kind)
    while walk.More():
        yield walk.Current()
        walk.Next()


def solids(path):
    """Each solid once, where its own definition puts it."""
    reader = STEPControl_Reader()
    if reader.ReadFile(path) != IFSelect_RetDone:
        return []
    reader.TransferRoots()
    found = []
    for solid in explore(reader.OneShape(), TopAbs_SOLID):
        solid = solid.Located(TopLoc_Location())
        if not any(solid.IsPartner(known) for known in found):
            found.append(solid)
    return found


def round_face(face):
    """The axis, and the radius at a distance along it, of a round face."""
    surface = BRepAdaptor_Surface(face)
    kind = surface.GetType()
    if kind in (GeomAbs_Plane, GeomAbs_Sphere, GeomAbs_Torus):
        return None
    if kind == GeomAbs_Cylinder:
        cylinder = surface.Cylinder()
        return xyz(cylinder.Location()), xyz(cylinder.Axis().Direction()), cylinder.Radius(), 0.0
    if kind == GeomAbs_Cone:
        cone = surface.Cone()
    else:
        look = ShapeAnalysis_CanonicalRecognition(face)
        cylinder, cone = gp_Cylinder(), gp_Cone()
        try:
            if look.IsCylinder(1e-3, cylinder):
                return xyz(cylinder.Location()), xyz(cylinder.Axis().Direction()), cylinder.Radius(), 0.0
            if not look.IsCone(1e-3, cone):
                return None
        except Standard_NullObject:
            # Its look for a cone fails on some surfaces that are none.
            return None
    axis = xyz(cone.Axis().Direction())
    return xyz(cone.Location()), axis, cone.RefRadius(), math.tan(cone.SemiAngle())


def reach(face, point, axis):
    """How far along an axis a face's edges go."""
    low, high = math.inf, -math.inf
    for edge in explore(face, TopAbs_EDGE):
        edge = AS_EDGE(edge)
        if IS_POINT(edge):
            continue
        curve = BRepAdaptor_Curve(edge)
        first, last = curve.FirstParameter(), curve.LastParameter()
        for i in range(17):
            place = xyz(curve.Value(first + (last - first) * i / 16))
            along = dot(add(place, point, -1.0), axis)
            low, high = min(low, along), max(high, along)
    return low, high


def places(solid):
    """Where to look: each axis and radius with the stretches of its faces."""
    walls = []
    for face in explore(solid, TopAbs_FACE):
        found = round_face(AS_FACE(face))
        if not found:
            continue
        point, axis, radius, slope = found
        axis = unit(axis)
        low, high = reach(AS_FACE(face), point, axis)
        if not low < high:
            continue
        for wall in walls:
            turn = dot(axis, wall['axis'])
            middle = add(point, axis, (low + high) / 2)
            off = add(middle, wall['point'], -1.0)
            along = dot(off, wall['axis'])
            level = radius + slope * (low + high) / 2
            if (abs(turn) > 1 - 1e-6
                    and math.dist(off, tuple(along * x for x in wall['axis'])) < 2e-3 * level
                    and abs(wall['radius'] + wall['slope'] * along - level) < 2e-3 * level
                    and abs(wall['slope'] - math.copysign(1, turn) * slope) < 2e-3):
                half = (high - low) / 2
                wall['parts'].append((along - half, along + half))
                break
        else:
            walls.append({'point': point, 'axis': axis, 'radius': radius, 'slope': slope,
                          'parts': [(low, high)]})
    for wall in walls:
        joined = []
        for low, high in sorted(wall.pop('parts')):
            if joined and low <= joined[-1][1] + 1e-3 * abs(wall['radius'] or 1):
                joined[-1][1] = max(joined[-1][1], high)
            else:
                joined.append([low, high])
        for low, high in joined:
            yield {**wall, 'low': low, 'high': high}


def is_hole(wall, state):
    axis = wall['axis']
    x = unit(cross(axis, (1, 0, 0) if abs(axis[0]) < 0.6 else (0, 1, 0)))
    y = cross(axis, x)

    def at(along, radius, turn):
        angle = 2 * math.pi * (turn + 0.31) / AROUND
        place = add(wall['point'], axis, along)
        return add(add(place, x, radius * math.cos(angle)), y, radius * math.sin(angle))

    low, high = wall['low'], wall['high']
    size = lambda along: abs(wall['radius'] + wall['slope'] * along)
    held = [False] * AROUND
    levels = [low + (high - low) * (level + 0.5) / LEVELS for level in range(LEVELS)]
    for along in levels:
        radius = size(along)
        for turn in range(AROUND):
            held[turn] = held[turn] or (
                state(at(along, radius * (1 - STEP), turn)) == TopAbs_OUT
                and state(at(along, radius * (1 + STEP), turn)) == TopAbs_IN)
    if not any(held):
        return False
    first = held.index(True)
    gap = longest = 0
    for turn in range(1, AROUND + 1):
        gap = 0 if held[(first + turn) % AROUND] else gap + 1
        longest = max(longest, gap)
    # A slot's end leaves half of the places open.
    if longest >= AROUND // 2 - 1:
        return False
    free = sum(all(state(at(along, size(along) * share / 20, turn)) == TopAbs_OUT
                   for share in range(20) for turn in range(0, AROUND, 6))
               for along in levels)
    if free * 2 < LEVELS:
        return False
    for along, away in ((low, -1), (high, 1)):
        radius = size(along)
        ring = [at(along + away * STEP * radius, radius * (1 - STEP), turn) for turn in range(AROUND)]
        if sum(state(place) == TopAbs_OUT for place in ring) * 2 > AROUND:
            return True
    return False


def holes(path):
    found = []
    for index, solid in enumerate(solids(path)):
        look = BRepClass3d_SolidClassifier(solid)

        def state(place):
            look.Perform(gp_Pnt(*place), 1e-7)
            return look.State()

        for wall in places(solid):
            if is_hole(wall, state):
                found.append({'solid': index, **wall})
    # A cone beside a cylinder is that hole's countersink or point.
    kept = []
    for hole in found:
        steeper = [other for other in found if other['solid'] == hole['solid']
                   and abs(other['slope']) < abs(hole['slope']) - 1e-6
                   and beside(hole, other)]
        blind = abs(hole['slope']) >= 1 - 1e-3 and not opens_both(hole)
        if not steeper and not blind:
            kept.append(hole)
    return kept


def opens_both(hole):
    ends = [abs(hole['radius'] + hole['slope'] * hole[end]) for end in ('low', 'high')]
    return min(ends) > 1e-6


def beside(cone, other):
    """Whether a wall shares a cone's axis and touches it."""
    if abs(dot(cone['axis'], other['axis'])) < 1 - 1e-6:
        return False
    scale = max(other['radius'], 1e-9)
    ends = [add(other['point'], other['axis'], other[end]) for end in ('low', 'high')]
    for end in ends:
        off = add(end, cone['point'], -1.0)
        along = dot(off, cone['axis'])
        if math.dist(off, tuple(along * x for x in cone['axis'])) > 1e-2 * scale:
            return False
        meets = abs(cone['radius'] + cone['slope'] * along)
        if (cone['low'] - 0.05 * scale <= along <= cone['high'] + 0.05 * scale
                and abs(meets - other['radius']) <= 0.05 * scale):
            return True
    return False


def matches(hole, other):
    """Whether a reported hole is one the judge found."""
    if abs(dot(hole['axis'], other['direction'])) < 1 - 1e-5:
        return False
    off = add(other['origin'], hole['point'], -1.0)
    along = dot(off, hole['axis'])
    radius = other['diameter'] / 2
    sizes = [abs(hole['radius'] + hole['slope'] * hole[end]) for end in ('low', 'high')]
    return (math.dist(off, tuple(along * x for x in hole['axis'])) <= 1e-2 * radius
            and min(sizes) * 0.99 <= radius <= max(sizes) * 1.01
            and hole['low'] - radius <= along <= hole['high'] + radius)


def judge(task):
    row, known = task
    def late(*_):
        raise TimeoutError

    signal.signal(signal.SIGALRM, late)
    signal.alarm(SECONDS)
    out = {'file': row['file'], 'kinds': [body['kind'] for body in row.get('bodies', [])]}
    try:
        true = holes(row['file']) if known is None else known
    except Exception as error:  # noqa: BLE001 - the file is left out and counted
        return {**out, 'skipped': repr(error)}
    finally:
        signal.alarm(0)
    if 'refused' in row:
        return {**out, 'skipped': 'not opened: ' + row['refused'][:200]}
    told = []
    for body in row['bodies']:
        for hole in body.get('holes', []):
            told.append({**hole, 'kind': body['kind']})
    pairs = [[matches(hole, other) for other in told] for hole in true]
    return {
        **out, 'holes': true, 'judged': len(true), 'told': len(told),
        'found': sum(any(line) for line in pairs),
        'missed': [hole for hole, line in zip(true, pairs) if not any(line)],
        'false': [other for i, other in enumerate(told) if not any(line[i] for line in pairs)],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('found')
    parser.add_argument('--truth')
    parser.add_argument('--save')
    parser.add_argument('--label', default='holes')
    parser.add_argument('--out')
    parser.add_argument('--jobs', type=int, default=4)
    args = parser.parse_args()
    with open(args.found, encoding='utf-8') as lines:
        rows = [json.loads(line) for line in lines]
    known = {}
    if args.truth:
        with open(args.truth, encoding='utf-8') as lines:
            known = {row['file']: row['holes'] for row in map(json.loads, lines)}
        rows = [row for row in rows if row['file'] in known]
    tasks = [(row, known.get(row['file'])) for row in rows]
    if args.truth:
        judged = [judge(task) for task in tasks]
    else:
        judged = []
        with Pool(args.jobs, maxtasksperchild=8) as pool:
            for row in pool.imap_unordered(judge, tasks):
                judged.append(row)
                print(f"{len(judged)} of {len(tasks)}", end='\r', file=sys.stderr, flush=True)
        judged.sort(key=lambda row: row['file'])
    if args.save:
        with open(args.save, 'w', encoding='utf-8') as out:
            out.writelines(json.dumps({'file': row['file'], 'holes': row['holes']}) + '\n'
                           for row in judged if 'holes' in row)
    if args.out:
        with open(args.out, 'w', encoding='utf-8') as out:
            out.writelines(json.dumps(row) + '\n' for row in judged)
    counted = [row for row in judged if 'judged' in row]
    print(json.dumps({
        'label': args.label, 'files': len(rows), 'judged_files': len(counted),
        'holes': sum(row['judged'] for row in counted),
        'found': sum(row['found'] for row in counted),
        'missed': sum(len(row['missed']) for row in counted),
        'false': sum(len(row['false']) for row in counted),
    }))


if __name__ == '__main__':
    main()
