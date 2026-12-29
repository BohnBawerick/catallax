#!/usr/bin/env python3
"""The volume each step should give, from OpenCASCADE doing the step itself.

    python truth.py [--list list] [--parts a,b]      (needs cadquery-ocp 8.0.1.1)

Each line that has no "truth" gets one where OpenCASCADE can do the step and
its result passes its own check. The check on every batch then fails a volume
that differs, whatever main gave when the line was recorded. A line whose truth
came from a formula keeps it. Lines where the recorded volume already differs
are printed: each is a fault of one of the two, to be looked at.
"""
import argparse
import concurrent.futures
import itertools
import json
import math
import re
from pathlib import Path
import subprocess
import sys

import guard

# One part's steps. OpenCASCADE's offsets can run without end.
TIMEOUT = 420


class Judge:
    """OpenCASCADE's reading of one part and of the steps on it."""

    def __init__(self, path):
        from OCP.STEPControl import STEPControl_Reader
        self.reader = STEPControl_Reader()
        if self.reader.ReadFile(str(path)) != 1:
            raise ValueError('not read')
        self.reader.TransferRoots()
        self.shape = self.reader.OneShape()
        self.path, self.entities = path, None

    def faces(self, shape):
        return walk(shape, 'FACE')

    def face(self, key):
        """The shape's face that the file's face entity "#n" became: the one
        with the same corners. Read from the file, since OpenCASCADE's binding
        does not give the entity back. A part of an assembly, whose corners the
        file states in another frame, is not found and stays unjudged."""
        from OCP.BRep import BRep_Tool
        from OCP.BRepAdaptor import BRepAdaptor_Surface
        from OCP.TopoDS import TopoDS
        if self.entities is None:
            text = re.sub(r'/\*.*?\*/', '', Path(self.path).read_text(errors='replace'), flags=re.S)
            self.entities = {f'#{n}': body for n, body in re.findall(r'#(\d+)\s*=\s*(.*?);\s*(?=#\d+\s*=|ENDSEC)', text, re.S)}

        def refs(name):
            return re.findall(r'#\d+', self.entities[name])

        corners = []
        for bound in refs(key)[:-1]:
            for loop in refs(bound):
                for oriented in refs(loop):
                    if 'ORIENTED_EDGE' not in self.entities[oriented]:
                        continue
                    for vertex in refs(refs(oriented)[0])[:2]:
                        (point,) = refs(vertex)
                        values = self.entities[point].rsplit('(', 1)[1].split(')')[0]
                        corners.append(tuple(float(v) for v in values.split(',')))
        flat = self.entities[refs(key)[-1]].startswith('PLANE')

        def matches(face, unit):
            own = []
            for vertex in walk(face, 'VERTEX'):
                p = BRep_Tool.Pnt_s(vertex)
                own.append((p.X(), p.Y(), p.Z()))
            wanted = [tuple(unit * v for v in c) for c in corners]
            near = lambda a, group: any(math.dist(a, b) < 1e-5 * (1 + max(map(abs, a))) for b in group)
            return own and all(near(a, own) for a in wanted) and all(near(a, wanted) for a in own)

        kind = lambda face: str(BRepAdaptor_Surface(face).GetType()).endswith('Plane')
        for unit in (1.0, 25.4):
            found = [f for f in self.faces(self.shape) if matches(f, unit) and kind(f) == flat]
            if len(found) == 1:
                return found[0]
        raise ValueError(f'face {key} not found by its corners')

    def near(self, shape, point):
        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
        from OCP.BRepExtrema import BRepExtrema_DistShapeShape
        from OCP.gp import gp_Pnt
        vertex = BRepBuilderAPI_MakeVertex(gp_Pnt(*(float(c) for c in point))).Vertex()
        return min(self.faces(shape), key=lambda f: BRepExtrema_DistShapeShape(vertex, f).Value())


def walk(shape, kind):
    import OCP.TopAbs
    from OCP.TopExp import TopExp_Explorer
    from OCP.TopoDS import TopoDS
    cast = getattr(TopoDS, f'{kind.title()}_s', None) or getattr(TopoDS, kind.title())
    found, out = TopExp_Explorer(shape, getattr(OCP.TopAbs, f'TopAbs_{kind}')), []
    while found.More():
        item = cast(found.Current())
        if not any(item.IsSame(other) for other in out):
            out.append(item)
        found.Next()
    return out


# A mesh further than this share from the file's volume is meshed wrong. Its
# own measures of one spline face differ by several parts in a thousand.
MESH_OFF = 5e-3
# An integral and a mesh this close need no third opinion.
AGREE = 5e-4


def spread(pair):
    a, b = pair
    return abs(a - b) / max(abs(a), abs(b), 1e-30)


def consensus(integral, gauss, mesh, kronrod):
    """The volume a file holds. OpenCASCADE's adaptive integral, fixed Gauss
    integral, Gauss-Kronrod integral and mesh each go wrong on some spline
    faces, sometimes two at once, so the volume is what two of them agree on:
    the adaptive integral where the mesh bears it out, else the closest pair,
    else (none agree, or the file holds nothing) the middle one, with a mesh
    that could not be made counting as nothing. `kronrod` is called only when
    needed. The second value is the mesh's figure where the mesh is off."""
    meshed = mesh or 0.0
    if mesh is not None and spread((integral, mesh)) <= AGREE:
        found = integral
    else:
        # In this order, so that of a pair the more exact one is given.
        measured = [integral, kronrod(), gauss] + ([] if mesh is None else [mesh])
        closest = min(itertools.combinations(measured, 2), key=spread)
        found = closest[0] if spread(closest) <= MESH_OFF else sorted((integral, gauss, meshed))[1]
    off = mesh is None or abs(mesh - found) > MESH_OFF * abs(found)
    return found, meshed if off else None


def measures(shape):
    """OpenCASCADE's volume of a shape's solids and, where it meshes them to
    another one, the mesh's."""
    from OCP.BRepGProp import BRepGProp
    from OCP.GProp import GProp_GProps
    def summed(measure):
        total = 0.0
        for solid in walk(shape, 'SOLID'):
            found = GProp_GProps()
            measure(solid, found)
            total += found.Mass()
        return total

    return consensus(
        summed(lambda solid, found: BRepGProp.VolumeProperties_s(solid, found, 1e-7, True)),
        summed(lambda solid, found: BRepGProp.VolumeProperties_s(solid, found, True)),
        mesh_volume(shape),
        lambda: summed(lambda solid, found: BRepGProp.VolumePropertiesGK_s(solid, found, 1e-6)))


def volume(shape):
    return measures(shape)[0]


def mesh_volume(shape):
    """The volume inside a mesh of the shape's solids, or none if one is not whole."""
    from OCP.BRep import BRep_Tool
    from OCP.BRepMesh import BRepMesh_IncrementalMesh
    from OCP.TopAbs import TopAbs_REVERSED
    from OCP.TopLoc import TopLoc_Location
    size = box_volume(shape) ** (1 / 3)
    BRepMesh_IncrementalMesh(shape, size * 5e-5, False, 0.1, True)
    total = 0.0
    for solid in walk(shape, 'SOLID'):
        for face in walk(solid, 'FACE'):
            where = TopLoc_Location()
            mesh = BRep_Tool.Triangulation_s(face, where)
            if mesh is None:
                return None
            move = where.Transformation()
            for i in range(1, mesh.NbTriangles() + 1):
                corners = [mesh.Node(k).Transformed(move) for k in mesh.Triangle(i).Get()]
                if face.Orientation() == TopAbs_REVERSED:
                    corners.reverse()
                a, b, c = ((p.X(), p.Y(), p.Z()) for p in corners)
                total += (a[0] * (b[1] * c[2] - b[2] * c[1]) + a[1] * (b[2] * c[0] - b[0] * c[2])
                          + a[2] * (b[0] * c[1] - b[1] * c[0])) / 6
    return total


def box_corners(shape):
    from OCP.Bnd import Bnd_Box
    from OCP.BRepBndLib import BRepBndLib
    box = Bnd_Box()
    BRepBndLib.Add_s(shape, box, False)
    return box.CornerMin(), box.CornerMax()


def box_volume(shape):
    low, high = box_corners(shape)
    return (high.X() - low.X()) * (high.Y() - low.Y()) * (high.Z() - low.Z())


def placed(shape, pose):
    from OCP.BRepBuilderAPI import BRepBuilderAPI_Transform
    from OCP.gp import gp_Quaternion, gp_Trsf, gp_Vec
    w, x, y, z = (float(v) for v in pose['rotation'])
    move = gp_Trsf()
    move.SetRotation(gp_Quaternion(x, y, z, w))
    move.SetTranslationPart(gp_Vec(*(float(v) for v in pose['translation'])))
    return BRepBuilderAPI_Transform(shape, move, True).Shape()


def done(maker):
    maker.Build()
    if not maker.IsDone():
        raise ValueError('not built')
    return maker.Shape()


def one_solid(shape):
    solids = walk(shape, 'SOLID')
    if len(solids) != 1:
        raise ValueError('several solids')
    return solids[0]


def drilled(shape, point, way, radius):
    """A through hole. It starts on the face its point is on and goes one way
    (docs/RECIPE.md section 4.3): over the point it takes the lip of a face that
    leans or is curved, and leaves what stands in front across open space."""
    from OCP import BRepAlgoAPI, BRepPrimAPI
    from OCP.Bnd import Bnd_Box
    from OCP.BRepBndLib import BRepBndLib
    from OCP.BRepBuilderAPI import BRepBuilderAPI_Transform
    from OCP.gp import gp_Ax2, gp_Ax3, gp_Trsf, gp_Vec
    low, high = box_corners(shape)
    reach = point.Distance(low) + point.Distance(high) + low.Distance(high)

    def column(start, length):
        return BRepPrimAPI.BRepPrimAPI_MakeCylinder(gp_Ax2(start, way), radius, length).Shape()

    back = point.Translated(gp_Vec(way).Multiplied(-reach))
    upright = gp_Trsf()
    upright.SetTransformation(gp_Ax3(point, way.Reversed()))

    def heights(solid):
        box = Bnd_Box()
        BRepBndLib.AddOptimal_s(BRepBuilderAPI_Transform(solid, upright, True).Shape(), box, False, False)
        return box.CornerMin().Z(), box.CornerMax().Z()

    over = done(BRepAlgoAPI.BRepAlgoAPI_Common(shape, column(back, reach)))
    lip, front = [], []
    for solid in walk(over, 'SOLID'):
        (lip if heights(solid)[0] <= 1e-3 else front).append(solid)
    if any(heights(solid)[1] > 1e-3 for solid in lip) and starts_square(shape, point, way):
        # A wall beside the mouth. How much of it stays is the rule's own
        # business, and no plain cut tells it.
        raise ValueError('a wall stands beside the mouth of the hole')
    if not front:
        return done(BRepAlgoAPI.BRepAlgoAPI_Cut(shape, column(back, 2 * reach)))
    shape = done(BRepAlgoAPI.BRepAlgoAPI_Cut(shape, column(point, reach)))
    for solid in lip:
        shape = done(BRepAlgoAPI.BRepAlgoAPI_Cut(shape, solid))
    return shape


def starts_square(shape, point, way):
    """Whether a flat face square to the hole goes through its point."""
    from OCP.BRepAdaptor import BRepAdaptor_Surface
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
    from OCP.BRepExtrema import BRepExtrema_DistShapeShape
    from OCP.GeomAbs import GeomAbs_SurfaceType
    corner = BRepBuilderAPI_MakeVertex(point).Vertex()
    for face in walk(shape, 'FACE'):
        surface = BRepAdaptor_Surface(face)
        if surface.GetType() == GeomAbs_SurfaceType.GeomAbs_Plane \
                and surface.Plane().Axis().Direction().IsParallel(way, 1e-6) \
                and BRepExtrema_DistShapeShape(corner, face).Value() <= 1e-3:
            return True
    return False


def apply(judge, values, step, tools):
    """The value of one recipe step."""
    from OCP import BRepAlgoAPI, BRepPrimAPI
    from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
    from OCP.BRepOffset import BRepOffset_Mode
    from OCP.BRepOffsetAPI import BRepOffsetAPI_MakeOffsetShape, BRepOffsetAPI_MakeThickSolid
    from OCP.GeomAbs import GeomAbs_JoinType
    from OCP.OCP.collections import List_TopoDS_Shape
    from OCP.gp import gp_Ax2, gp_Dir, gp_Pln, gp_Pnt, gp_Trsf, gp_Vec, gp_Ax3
    op = step['op']
    number = lambda key: float(step[key])
    if op == 'block':
        return placed(BRepPrimAPI.BRepPrimAPI_MakeBox(*(float(v) for v in step['size'])).Shape(), step['pose'])
    if op == 'sphere':
        return placed(BRepPrimAPI.BRepPrimAPI_MakeSphere(number('radius')).Shape(), step['pose'])
    if op == 'cylinder':
        return placed(BRepPrimAPI.BRepPrimAPI_MakeCylinder(number('radius'), number('height')).Shape(), step['pose'])
    if op == 'cone':
        return placed(BRepPrimAPI.BRepPrimAPI_MakeCone(
            number('base_radius'), number('top_radius'), number('height')).Shape(), step['pose'])
    if op == 'torus':
        return placed(BRepPrimAPI.BRepPrimAPI_MakeTorus(number('major'), number('minor')).Shape(), step['pose'])
    if op == 'import_step':
        return placed(Judge(tools[step['file']['sha256']]).shape, step['pose'])
    if op == 'boolean':
        make = {'subtract': BRepAlgoAPI.BRepAlgoAPI_Cut, 'union': BRepAlgoAPI.BRepAlgoAPI_Fuse,
                'intersect': BRepAlgoAPI.BRepAlgoAPI_Common}[step['kind']]
        return done(make(values[step['target']], values[step['tool']]))
    if op == 'mirror':
        plane = step['plane']
        turn = gp_Trsf()
        turn.SetMirror(gp_Ax2(gp_Pnt(*(float(c) for c in plane['point'])), gp_Dir(*(float(c) for c in plane['normal']))))
        from OCP.BRepBuilderAPI import BRepBuilderAPI_Transform
        mirrored = BRepBuilderAPI_Transform(values[step['body']], turn, True).Shape()
        if step['keep_original']:
            return done(BRepAlgoAPI.BRepAlgoAPI_Fuse(values[step['body']], mirrored))
        return mirrored
    if op == 'hole':
        shape = values[step['target']]
        if step['depth'] != 'through' or step.get('head'):
            raise ValueError('only through holes are judged')
        for at in step['at']:
            way = gp_Dir(*(float(c) for c in at['direction']))
            point = gp_Pnt(*(float(c) for c in at['point']))
            shape = drilled(shape, point, way, number('diameter') / 2)
        return shape
    if op == 'fillet':
        shape = values[step['body']]
        maker = BRepFilletAPI_MakeFillet(shape)
        added = []
        for reference in step['edges']:
            first, second = (judge.face(side['role']['imported']['key']) for side in reference['between'])
            for edge in walk(first, 'EDGE'):
                if any(edge.IsSame(other) for other in walk(second, 'EDGE')) and \
                        not any(edge.IsSame(other) for other in added):
                    added.append(edge)
                    if maker.Contour(edge) == 0:
                        maker.Add(number('radius'), edge)
        if not added:
            raise ValueError('no edge')
        return done(maker)
    if op in ('shell', 'offset'):
        shape = one_solid(values[step['body']])
        open_faces = List_TopoDS_Shape()
        for reference in step.get('open', []):
            if 'near' in reference:
                open_faces.Append(judge.near(shape, reference['near']))
            else:
                open_faces.Append(judge.face(reference['face']['role']['imported']['key']))
        distance = number('distance') if op == 'offset' else -number('thickness')
        join = GeomAbs_JoinType.GeomAbs_Arc
        if open_faces.Size():
            maker = BRepOffsetAPI_MakeThickSolid()
            maker.MakeThickSolidByJoin(shape, open_faces, distance, 1e-5, BRepOffset_Mode.BRepOffset_Skin,
                                       False, False, join)
            return done(maker)
        maker = BRepOffsetAPI_MakeOffsetShape()
        maker.PerformByJoin(shape, distance, 1e-5, BRepOffset_Mode.BRepOffset_Skin, False, False, join)
        moved = solid_of(done(maker))
        if op == 'offset':
            return moved
        return done(BRepAlgoAPI.BRepAlgoAPI_Cut(shape, moved))
    raise ValueError(f'no judge for {op}')


def solid_of(shape):
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeSolid
    from OCP.TopAbs import TopAbs_SOLID
    if shape.ShapeType() == TopAbs_SOLID:
        return shape
    shells = walk(shape, 'SHELL')
    if len(shells) != 1:
        raise ValueError('several shells')
    solid = BRepBuilderAPI_MakeSolid(shells[0]).Solid()
    if volume(solid) < 0:
        solid.Reverse()
    return solid


def move_face(judge, step):
    """The part with one face pushed out and its neighbours running on."""
    from OCP.BRepOffset import BRepOffset_MakeOffset, BRepOffset_Mode
    from OCP.GeomAbs import GeomAbs_JoinType
    face = judge.face(step['face'])
    holding = [s for s in walk(judge.shape, 'SOLID') if any(f.IsSame(face) for f in walk(s, 'FACE'))]
    maker = BRepOffset_MakeOffset()
    maker.Initialize(holding[0], 0.0, 1e-5, BRepOffset_Mode.BRepOffset_Skin, True, False,
                     GeomAbs_JoinType.GeomAbs_Intersection)
    maker.SetOffsetOnFace(face, float(step['by']))
    maker.MakeOffsetShape()
    if not maker.IsDone():
        raise ValueError('not built')
    others = sum(volume(s) for s in walk(judge.shape, 'SOLID') if not s.IsSame(holding[0]))
    return solid_of(maker.Shape()), others


def judge_part(job):
    """Prints {step: volume} for one part, a line a step as it is found."""
    from OCP.BRepCheck import BRepCheck_Analyzer
    from OCP.Message import Message, Message_Printer
    Message.DefaultMessenger_s().RemovePrinters(Message_Printer.get_type_descriptor_s())
    judge = Judge(job['file'])

    def say(name, value):
        sys.stdout.write(f'@{json.dumps([name, value])}\n')
        sys.stdout.flush()

    for name, step in job['steps'].items():
        try:
            others = 0.0
            if name == 'open':
                made = judge.shape
            elif isinstance(step, dict):
                made, others = move_face(judge, step)
            else:
                values = {'part': judge.shape}
                for one in step:
                    values[one['id']] = apply(judge, values, one, job['tools'])
                made = values[step[-1]['id']]
            if name != 'open' and not BRepCheck_Analyzer(made).IsValid():
                continue
            found = volume(made)
            # OpenCASCADE can call a broken result valid and give it any
            # volume, or give the part back unchanged. No solid holds more than
            # its box; a hole or a hollow takes material away; a moved face
            # changes the volume.
            if not 0 < found <= box_volume(made) * 1.001:
                continue
            before = volume(judge.shape)
            takes = isinstance(step, list) and (step[-1]['op'] in ('hole', 'shell') or name == 'drill')
            if takes and found + others > before * (1 - 1e-7):
                continue
            if name == 'move' and abs(found + others - before) <= before * 1e-7:
                continue
            say(name, found + others)
        except Exception as error:
            print(f'{name}: {error}', file=sys.stderr)


def read_files(paths):
    """Prints what OpenCASCADE reads in each saved file: its volume, and the
    mesh's where that is another."""
    from OCP.Message import Message, Message_Printer
    Message.DefaultMessenger_s().RemovePrinters(Message_Printer.get_type_descriptor_s())
    for path in paths:
        try:
            found = measures(Judge(path).shape)
        except Exception as error:
            print(f'{path}: {error}', file=sys.stderr)
            continue
        sys.stdout.write(f'@{json.dumps([path, found])}\n')
        sys.stdout.flush()


def apart(mode, job):
    """What a mode of this file prints, from a process of its own, so that a
    hang or a crash costs one part."""
    try:
        out = subprocess.run([sys.executable, __file__, mode, json.dumps(job)],
                             capture_output=True, timeout=TIMEOUT).stdout
    except subprocess.TimeoutExpired as late:
        out = late.stdout or b''
    found = (json.loads(line[1:]) for line in out.decode(errors='replace').splitlines() if line.startswith('@'))
    return dict(found)


def judged(job):
    """{step: volume} of one part's steps."""
    return apart('--job', job)


def file_volumes(paths):
    """{path: [volume, mesh]} of saved files. A file OpenCASCADE cannot read is
    left out."""
    return apart('--read', paths)


def add_truths(rows, cache, jobs=4, names=None, root=guard.ROOT):
    """Adds "truth" to the lines that lack one. Returns the lines where the
    recorded volume differs from it."""
    parts = guard.by_part(rows)

    def one(name):
        lines = parts[name]
        if any('census' in row for row in lines):
            return name, {}
        wanted = {row['step']: row.get('do') for row in lines if 'truth' not in row}
        if not wanted:
            return name, {}
        head = next(row for row in lines if row['step'] == 'open')
        steps = {row['step']: row.get('do') for row in lines}
        job = {'file': str(guard.source(head, cache, root)), 'steps': wanted,
               'tools': guard.tools_of(steps, root)}
        return name, judged(job)

    differ = []
    cache.mkdir(parents=True, exist_ok=True)
    with concurrent.futures.ThreadPoolExecutor(jobs) as pool:
        for name, found in pool.map(one, [n for n in parts if names is None or n in names]):
            for row in parts[name]:
                if row['step'] in found:
                    row['truth'] = float(f"{found[row['step']]:.10g}")
                    row['truth_by'] = 'occt'
                if not guard.built(row['answer']):
                    continue
                truth = row.get('truth')
                if truth is not None and not guard.agrees(row['answer'], truth):
                    differ.append(f"{name} {row['step']}: recorded {row['answer']['volume']}, "
                                  f"{row['truth_by']} gives {truth}, stated within {row['answer']['within']:.3g}")
                if guard.misread(row['answer'], truth):
                    read, expected = guard.misread(row['answer'], truth)
                    differ.append(f"{name} {row['step']}: the saved file reads {read}, not {expected}")
                if 'mesh' in row['answer']:
                    differ.append(f"{name} {row['step']}: the saved file reads {row['answer']['file']} "
                                  f"and meshes to {row['answer']['mesh']}")
            print(f'{name}: {len(found)} judged', flush=True)
    return differ


def main():
    if sys.argv[1:2] == ['--job']:
        judge_part(json.loads(sys.argv[2]))
        return 0
    if sys.argv[1:2] == ['--read']:
        read_files(json.loads(sys.argv[2]))
        return 0
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--list', type=Path, default=guard.LIST)
    parser.add_argument('--parts', help='only these parts, comma separated')
    parser.add_argument('--jobs', type=int, default=4)
    parser.add_argument('--cache', type=Path, default=Path.home() / '.cache' / 'catallax-guard')
    args = parser.parse_args()
    rows = guard.read_list(guard.list_text(args.list))
    names = args.parts.split(',') if args.parts else None
    differ = add_truths(rows, args.cache, args.jobs, names)
    guard.write_list(args.list, list(rows.values()))
    print(f'{len(differ)} lines differ from their truth.')
    print('\n'.join(differ))
    return 0


if __name__ == '__main__':
    sys.exit(main())
