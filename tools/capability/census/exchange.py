"""The file-exchange check of the P1 profile, run with OpenCASCADE (OCP 8.0.1.1).

The same default STEP transfer, with no explicit fix, is applied to three
files: the source, Catallax's export and OpenCASCADE's own re-export of the
healed source. Each must give a valid whole with valid solids and no free
non-solid topology. Catallax's export is then compared with the source
against a budget frozen from the source alone: material components and
cavities, volume and area, two-sided boundary deviation and fixed
inside/outside witnesses. Explicit healing is reported for each side, never
credited. The strict raw-builder result stays a separate portability stress
test.

    python3 -B exchange.py SOURCE.step EXPORT.step OUT.json [--work DIR]

Measurement only; exchange_verdict() in this module turns a record into the
verdict, so it can be tested without OpenCASCADE.
"""
import json
import math
import random
import sys
import time
from pathlib import Path

PROFILE = Path(__file__).resolve().with_name('p1.json')


def budget(source, rule):
    """The frozen tolerance budget of one source, from its transfer record and the profile rule."""
    diagonal = source['bbox_diagonal_mm']
    length = max(rule['tolerance_factor'] * source['max_tolerance_mm'], rule['relative_length'] * diagonal,
                 rule['minimum_length_mm'])
    area = source['area_mm2']
    return {'length_mm': length, 'volume_mm3': 2 * length * area,
            'area_mm2': max(rule['relative_area'] * area, rule['area_length_factor'] * length * area / max(diagonal, 1e-300))}


def transfer_ok(record):
    return bool(record and record.get('transferred') and record.get('whole_valid') and record.get('solid_count', 0) > 0
                and record.get('valid_solid_count') == record.get('solid_count') and not record.get('free_topology'))


def exchange_verdict(row, record, rule):
    """(verdict, blocker) for one file: pass, fail, unjudged or not_applicable.

    row is the Catallax observation; record is this module's measurement.
    A file whose source the default transfer cannot read is not applicable:
    the rule has no reference for it.
    """
    if record is None or record.get('error') == 'timeout':
        return 'unjudged', 'exchange_timeout'
    source = record.get('source')
    if not transfer_ok(source):
        return 'not_applicable', 'source_default_transfer'
    if row.get('outcome') != 'full':
        return 'fail', 'incomplete_source_admission'
    if not row.get('source_document_exported'):
        return 'fail', 'occurrences_not_preserved'
    if not transfer_ok(record.get('export')):
        return 'fail', 'export_default_transfer'
    if not transfer_ok(record.get('self_export')):
        # The control fails: the reader cannot judge this source fairly.
        return 'unjudged', 'self_export_default_transfer'
    f = record.get('fidelity')
    if not f or f.get('error'):
        return 'unjudged', 'fidelity_not_measured'
    b = budget(source, rule)
    checks = [
        ('components', f['solids'][0] == f['solids'][1]),
        ('cavities', f['cavities'][0] == f['cavities'][1]),
        ('volume', abs(f['volume'][1] - f['volume'][0]) <= b['volume_mm3']),
        ('area', abs(f['area'][1] - f['area'][0]) <= b['area_mm2']),
        ('boundary_deviation', f['deviation_mm'] <= b['length_mm']),
        ('witnesses', f['witness_disagreements'] == 0),
    ]
    for name, ok in checks:
        if not ok:
            return 'fail', name
    return 'pass', ''


# OpenCASCADE side ---------------------------------------------------------------------

def occt():
    import OCP  # noqa: F401
    from OCP import BRepCheck, BRepGProp, GProp, IFSelect, STEPControl, ShapeFix, TopAbs, TopExp, BRep, Bnd, BRepBndLib
    from OCP import BRepExtrema, BRepClass3d, BRepMesh, BRepBuilderAPI, gp, TopoDS, TopLoc
    return locals()


def unique(O, shape, kind, avoid=None):
    out = []
    ex = O['TopExp'].TopExp_Explorer(shape, kind) if avoid is None else O['TopExp'].TopExp_Explorer(shape, kind, avoid)
    while ex.More():
        item = ex.Current()
        if not any(item.IsSame(p) for p in out):
            out.append(item)
        ex.Next()
    return out


def read(O, path):
    reader = O['STEPControl'].STEPControl_Reader()
    if reader.ReadFile(str(path)) != O['IFSelect'].IFSelect_RetDone:
        return None
    reader.TransferRoots()
    shape = reader.OneShape()
    return None if shape.IsNull() else shape


def max_tolerance(O, shape):
    T = O['TopAbs']
    tool = O['BRep'].BRep_Tool
    worst = 0.0
    for v in unique(O, shape, T.TopAbs_VERTEX):
        worst = max(worst, tool.Tolerance_s(O['TopoDS'].TopoDS.Vertex(v)))
    for e in unique(O, shape, T.TopAbs_EDGE):
        worst = max(worst, tool.Tolerance_s(O['TopoDS'].TopoDS.Edge(e)))
    return worst


def describe(O, shape):
    T = O['TopAbs']
    analyzer = O['BRepCheck'].BRepCheck_Analyzer
    solids = unique(O, shape, T.TopAbs_SOLID)
    free = {name: len(unique(O, shape, kind, owner)) for name, kind, owner in (
        ('shell', T.TopAbs_SHELL, T.TopAbs_SOLID), ('face', T.TopAbs_FACE, T.TopAbs_SHELL),
        ('wire', T.TopAbs_WIRE, T.TopAbs_FACE), ('edge', T.TopAbs_EDGE, T.TopAbs_WIRE),
        ('vertex', T.TopAbs_VERTEX, T.TopAbs_EDGE))}
    box = O['Bnd'].Bnd_Box()
    O['BRepBndLib'].BRepBndLib.Add_s(shape, box)
    lo, hi = box.CornerMin(), box.CornerMax()
    props = O['GProp'].GProp_GProps()
    O['BRepGProp'].BRepGProp.SurfaceProperties_s(shape, props, 1e-9)
    return {'transferred': True, 'whole_valid': analyzer(shape).IsValid(), 'solid_count': len(solids),
            'valid_solid_count': sum(analyzer(s).IsValid() for s in solids),
            'free_topology': sum(free.values()), 'free': free, 'max_tolerance_mm': max_tolerance(O, shape),
            'bbox_diagonal_mm': math.dist((lo.X(), lo.Y(), lo.Z()), (hi.X(), hi.Y(), hi.Z())),
            'area_mm2': props.Mass()}


def healing(O, shape):
    """Explicit default ShapeFix, reported and never credited."""
    fixer = O['ShapeFix'].ShapeFix_Shape(shape)
    changed = fixer.Perform()
    healed = fixer.Shape()
    if healed.IsNull():
        return {'changed': bool(changed), 'valid': False}, None
    return {'changed': bool(changed), 'valid': O['BRepCheck'].BRepCheck_Analyzer(healed).IsValid(),
            'max_tolerance_mm': max_tolerance(O, healed)}, healed


def mass(O, shape):
    props = O['GProp'].GProp_GProps()
    O['BRepGProp'].BRepGProp.VolumeProperties_s(shape, props, 1e-9, False)
    area = O['GProp'].GProp_GProps()
    O['BRepGProp'].BRepGProp.SurfaceProperties_s(shape, area, 1e-9)
    return props.Mass(), area.Mass()


def surface_points(O, shape, count, seed):
    """Points on the faces of a shape: mesh nodes, which lie on the exact surfaces."""
    O['BRepMesh'].BRepMesh_IncrementalMesh(shape, 0.5, False, 0.5, True)
    points = []
    for face in unique(O, shape, O['TopAbs'].TopAbs_FACE):
        location = O['TopLoc'].TopLoc_Location()
        mesh = O['BRep'].BRep_Tool.Triangulation_s(O['TopoDS'].TopoDS.Face(face), location)
        if mesh is None:
            continue
        transform = location.Transformation()
        for i in range(1, mesh.NbNodes() + 1):
            p = mesh.Node(i).Transformed(transform)
            points.append((p.X(), p.Y(), p.Z()))
    random.Random(seed).shuffle(points)
    return points[:count]


def boundary(O, shape):
    """The shells of a shape as one compound: distances to it are distances to the boundary.

    A distance to a solid is zero anywhere inside it, so it cannot measure how
    far an interior point or an inner surface is from the boundary.
    """
    builder = O['BRep'].BRep_Builder()
    compound = O['TopoDS'].TopoDS_Compound()
    builder.MakeCompound(compound)
    for shell in unique(O, shape, O['TopAbs'].TopAbs_SHELL):
        builder.Add(compound, shell)
    for face in unique(O, shape, O['TopAbs'].TopAbs_FACE, O['TopAbs'].TopAbs_SHELL):
        builder.Add(compound, face)
    return compound


def distance(O, points, shape):
    worst = 0.0
    for x, y, z in points:
        vertex = O['BRepBuilderAPI'].BRepBuilderAPI_MakeVertex(O['gp'].gp_Pnt(x, y, z)).Vertex()
        d = O['BRepExtrema'].BRepExtrema_DistShapeShape(vertex, shape)
        if not d.IsDone():
            return math.inf
        worst = max(worst, d.Value())
    return worst


def inside(O, shape, p, tolerance):
    solids = unique(O, shape, O['TopAbs'].TopAbs_SOLID)
    for s in solids:
        c = O['BRepClass3d'].BRepClass3d_SolidClassifier(s, O['gp'].gp_Pnt(*p), tolerance)
        if c.State() == O['TopAbs'].TopAbs_IN:
            return True
    return False


def fidelity(O, source, export, source_record, rule, seed):
    b = budget(source_record, rule)
    T = O['TopAbs']
    def cavities(shape):
        return sum(max(0, len(unique(O, s, T.TopAbs_SHELL)) - 1) for s in unique(O, shape, T.TopAbs_SOLID))
    v0, a0 = mass(O, source)
    v1, a1 = mass(O, export)
    n = rule['boundary_samples']
    source_boundary, export_boundary = boundary(O, source), boundary(O, export)
    deviation = max(distance(O, surface_points(O, export, n, seed), source_boundary),
                    distance(O, surface_points(O, source, n, seed + 1), export_boundary))
    box = O['Bnd'].Bnd_Box()
    O['BRepBndLib'].BRepBndLib.Add_s(source, box)
    lo, hi = box.CornerMin(), box.CornerMax()
    rng = random.Random(seed + 2)
    clear = rule['witness_clearance_factor'] * b['length_mm']
    tested = disagreements = 0
    for _ in range(rule['witness_candidates']):
        if tested >= rule['witnesses']:
            break
        p = (rng.uniform(lo.X(), hi.X()), rng.uniform(lo.Y(), hi.Y()), rng.uniform(lo.Z(), hi.Z()))
        if distance(O, [p], source_boundary) < clear:
            continue
        tested += 1
        disagreements += inside(O, source, p, b['length_mm']) != inside(O, export, p, b['length_mm'])
    return {'solids': [len(unique(O, source, T.TopAbs_SOLID)), len(unique(O, export, T.TopAbs_SOLID))],
            'cavities': [cavities(source), cavities(export)], 'volume': [v0, v1], 'area': [a0, a1],
            'deviation_mm': deviation, 'witnesses_tested': tested, 'witness_disagreements': disagreements,
            'budget': b}


def measure(source_path, export_path, work, rule, seed=20261216):
    O = occt()
    import OCP
    record = {'ocp_version': OCP.__version__}
    source = read(O, source_path)
    if source is None:
        return record | {'source': {'transferred': False}}
    record['source'] = describe(O, source)
    record['source_healing'], healed = healing(O, source)
    work.mkdir(parents=True, exist_ok=True)
    if healed is not None:
        writer = O['STEPControl'].STEPControl_Writer()
        writer.Transfer(healed, O['STEPControl'].STEPControl_AsIs)
        target = work / 'occt-self-export.step'
        writer.Write(str(target))
        again = read(O, target)
        record['self_export'] = describe(O, again) if again is not None else {'transferred': False}
    if export_path is None:
        return record
    export = read(O, export_path)
    if export is None:
        return record | {'export': {'transferred': False}}
    record['export'] = describe(O, export)
    record['export_healing'], _ = healing(O, export)
    if transfer_ok(record['source']) and transfer_ok(record['export']):
        try:
            record['fidelity'] = fidelity(O, source, export, record['source'], rule, seed)
        except Exception as error:  # a measurement failure is unjudged, never a pass
            record['fidelity'] = {'error': f'{type(error).__name__}: {error}'}
    return record


def main(argv):
    source, export, out = Path(argv[0]), (Path(argv[1]) if argv[1] != '-' else None), Path(argv[2])
    work = Path(argv[4]) if len(argv) > 4 and argv[3] == '--work' else out.parent
    rule = json.loads(PROFILE.read_text())['exchange']['budget']
    start = time.monotonic()
    record = measure(source, export, work, rule)
    record['seconds'] = time.monotonic() - start
    tmp = out.with_name(out.name + '.tmp')
    tmp.write_text(json.dumps(record, sort_keys=True) + '\n')
    tmp.replace(out)


if __name__ == '__main__':
    main(sys.argv[1:])
