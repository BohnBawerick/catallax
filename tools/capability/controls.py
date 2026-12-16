"""Defect and equivalence controls: the harness must be able to fail.

A defect control mutates a known output so that it is wrong in one specific
way; the checks of its job must reject it and name the stage. An equivalence
control rewrites an output into a form that means the same solid; every check
must still accept it. The controls run on the outputs of a completed run, so
they cost no kernel time.
"""
import copy
import json
import math
import random

from oracle import brep
from oracle.part21 import Entity, Enum, Number, Ref, Typed, header_of, parse, write

CONTROLS = [
    {'id': 'defect-drop-occurrence', 'kind': 'defect', 'job': 'S2-disjoint-union', 'variant': 'base', 'mutation': 'drop-solid',
     'catch': ['step-structure', 'step-mass']},
    {'id': 'defect-invert-void', 'kind': 'defect', 'job': 'S2-nested-void', 'variant': 'base', 'mutation': 'invert-void',
     'catch': ['step-mass', 'step-orientation']},
    {'id': 'defect-flip-inner-trim', 'kind': 'defect', 'job': 'S2-subtract-through', 'variant': 'base', 'mutation': 'flip-inner-bound',
     'catch': ['step-mass', 'step-closure', 'step-orientation']},
    {'id': 'defect-shift-hole', 'kind': 'defect', 'job': 'F1-through', 'variant': 'base', 'mutation': 'shift-cylinder',
     'catch': ['step-mass', 'step-orientation', 'step-containment']},
    {'id': 'defect-swap-units', 'kind': 'defect', 'job': 'S1-block', 'variant': 'base', 'mutation': 'inch-units',
     'catch': ['step-structure', 'step-mass']},
    {'id': 'defect-detach-pcurve', 'kind': 'defect', 'job': 'S2-subtract-through', 'variant': 'base', 'mutation': 'drop-pcurve',
     'catch': ['step-structure']},
    {'id': 'defect-inflate-tolerance', 'kind': 'defect', 'job': 'S1-cylinder', 'variant': 'base', 'mutation': 'inflate-uncertainty',
     'catch': ['step-structure']},
    {'id': 'defect-forge-property', 'kind': 'defect', 'job': 'S1-sphere', 'variant': 'base', 'mutation': 'forge-volume',
     'catch': ['kernel-properties']},
    {'id': 'equivalent-renumber', 'kind': 'equivalent', 'job': 'E1-chain', 'variant': 'base', 'mutation': 'renumber'},
    {'id': 'equivalent-reverse-circle', 'kind': 'equivalent', 'job': 'S2-subtract-through', 'variant': 'turned', 'mutation': 'reverse-circles'},
    {'id': 'equivalent-split-ring', 'kind': 'equivalent', 'job': 'E1-rim', 'variant': 'base', 'mutation': 'split-rings'},
]


class Table:
    def __init__(self, text):
        self.header = header_of(text)
        self.e = parse(text)['entities']
        self.next = max(self.e) + 1

    def add(self, name, args):
        ident = self.next
        self.next += 1
        self.e[ident] = Entity(ident, name, args, {name: args})
        return Ref(ident)

    def set_args(self, ident, args):
        e = self.e[ident]
        self.e[ident] = Entity(ident, e.name, args, {e.name: args})

    def text(self, order=None):
        return write(self.header, self.e, order)

    def of(self, name):
        return [e for e in self.e.values() if e.name == name]


def drop_solid(t, manifest):
    rep = next(e for e in t.e.values() if e.name == 'ADVANCED_BREP_SHAPE_REPRESENTATION')
    items = rep.args[1]
    solids = [r for r in items if t.e[r.id].name in ('MANIFOLD_SOLID_BREP', 'BREP_WITH_VOIDS')]
    t.set_args(rep.id, [rep.args[0], [r for r in items if r != solids[-1]], rep.args[2]])


def invert_void(t, manifest):
    shell = t.of('ORIENTED_CLOSED_SHELL')[0]
    flipped = Enum('F') if shell.args[3] == Enum('T') else Enum('T')
    t.set_args(shell.id, shell.args[:3] + [flipped])


def flip_inner_bound(t, manifest):
    face = next(e for e in t.of('ADVANCED_FACE') if len(e.args[1]) > 1 and t.e[e.args[2].id].name == 'PLANE')
    bound = t.e[face.args[1][1].id]
    flipped = Enum('F') if bound.args[2] == Enum('T') else Enum('T')
    t.set_args(bound.id, bound.args[:2] + [flipped])


def reachable(t, start):
    seen, stack = set(), [start]
    while stack:
        ident = stack.pop()
        if ident in seen:
            continue
        seen.add(ident)
        for args in t.e[ident].parts.values():
            stack.extend(r.id for r in refs(args))
    return seen


def refs(value):
    if isinstance(value, Ref):
        yield value
    elif isinstance(value, (list, tuple)):
        for item in value:
            yield from refs(item)
    elif isinstance(value, Typed):
        yield from refs(value.args)


def shift_cylinder(t, manifest):
    face = next(e for e in t.of('ADVANCED_FACE') if t.e[e.args[2].id].name == 'CYLINDRICAL_SURFACE')
    for ident in reachable(t, face.id):
        e = t.e[ident]
        if e.name == 'CARTESIAN_POINT' and len(e.args[1]) == 3:
            x, y, z = (float(v) for v in e.args[1])
            t.set_args(ident, [e.args[0], [x + 1.0, y, z]])


def inch_units(t, manifest):
    unit = next(e for e in t.e.values() if 'LENGTH_UNIT' in e.parts and 'SI_UNIT' in e.parts)
    mm = t.add('SI_UNIT', ['*', Enum('MILLI'), Enum('METRE')])
    t.e[mm.id] = Entity(mm.id, 'LENGTH_UNIT', [], {'LENGTH_UNIT': [], 'NAMED_UNIT': ['*'], 'SI_UNIT': [Enum('MILLI'), Enum('METRE')]})
    measure = t.add('LENGTH_MEASURE_WITH_UNIT', [Typed('LENGTH_MEASURE', (Number('25.4'),)), mm])
    t.e[unit.id] = Entity(unit.id, 'CONVERSION_BASED_UNIT', ['INCH', measure],
                          {'CONVERSION_BASED_UNIT': ['INCH', measure], 'LENGTH_UNIT': [], 'NAMED_UNIT': ['*']})


def drop_pcurve(t, manifest):
    curve = next(e for e in t.of('SURFACE_CURVE') if e.args[2])
    t.set_args(curve.id, [curve.args[0], curve.args[1], curve.args[2][1:], curve.args[3]])


def inflate_uncertainty(t, manifest):
    for e in t.of('UNCERTAINTY_MEASURE_WITH_UNIT'):
        t.set_args(e.id, [Typed('LENGTH_MEASURE', (Number('0.01'),))] + e.args[1:])


def forge_volume(t, manifest):
    volume = manifest['properties']['volume']
    volume['lo'] = repr(float(volume['lo']) * 1.01)
    volume['hi'] = repr(float(volume['hi']) * 1.01)


def renumber(t, manifest):
    ids = sorted(t.e)
    rng = random.Random(10303)
    fresh = rng.sample(range(10, 10 * len(ids) + 10), len(ids))
    mapping = dict(zip(ids, fresh))

    def remap(value):
        if isinstance(value, Ref):
            return Ref(mapping[value.id])
        if isinstance(value, list):
            return [remap(v) for v in value]
        if isinstance(value, tuple):
            return tuple(remap(v) for v in value)
        if isinstance(value, Typed):
            return Typed(value.name, tuple(remap(v) for v in value.args))
        return value
    table = {}
    for ident, e in t.e.items():
        parts = {name: remap(args) for name, args in e.parts.items()}
        table[mapping[ident]] = Entity(mapping[ident], e.name, parts[e.name], parts)
    t.e = table
    order = list(table)
    rng.shuffle(order)
    return order


def circle_edges(t):
    for e in t.of('EDGE_CURVE'):
        geometry = t.e[e.args[3].id]
        curve = t.e[geometry.args[1].id] if geometry.name in ('SURFACE_CURVE', 'SEAM_CURVE') else geometry
        if curve.name == 'CIRCLE':
            yield e, geometry, curve


def reverse_circles(t, manifest):
    """Reverse each circle's parameter by flipping its axis, and keep every edge, pcurve and loop the same set."""
    for edge, geometry, curve in list(circle_edges(t)):
        place = t.e[curve.args[1].id]
        axis = t.e[place.args[2].id]
        flipped = t.add('DIRECTION', ['', [-float(v) for v in axis.args[1]]])
        new_place = t.add('AXIS2_PLACEMENT_3D', [place.args[0], place.args[1], flipped, place.args[3]])
        t.set_args(curve.id, [curve.args[0], new_place, curve.args[2]])
        sense = Enum('F') if edge.args[4] == Enum('T') else Enum('T')
        t.set_args(edge.id, edge.args[:4] + [sense])
        if geometry.name in ('SURFACE_CURVE', 'SEAM_CURVE'):
            for pc in geometry.args[2]:
                rep = t.e[t.e[pc.id].args[2].id]
                for item in rep.args[1]:
                    line = t.e[item.id]
                    if line.name != 'LINE':
                        raise ValueError('pcurve that is not a line')
                    vector = t.e[line.args[2].id]
                    d = t.e[vector.args[1].id]
                    new_d = t.add('DIRECTION', ['', [-float(v) for v in d.args[1]]])
                    t.set_args(vector.id, [vector.args[0], new_d, vector.args[2]])


def split_rings(t, manifest):
    """Split every closed circular edge in two at the antipode of its vertex."""
    rings = [(edge, curve) for edge, _, curve in circle_edges(t) if edge.args[1] == edge.args[2]]
    for edge, curve in rings:
        place = t.e[curve.args[1].id]
        frame = brep.Frame(point(t, place.args[1]), direction(t, place.args[2]), direction(t, place.args[3]))
        r = float(curve.args[2])
        start = point(t, t.e[edge.args[1].id].args[1])
        x, y, _ = frame.local(start)
        theta = math.atan2(y, x) + math.pi
        p = frame.world(r * math.cos(theta), r * math.sin(theta), 0.0)
        cp = t.add('CARTESIAN_POINT', ['', list(p)])
        vertex = t.add('VERTEX_POINT', ['', cp])
        # The halves keep the edge's sense, so each runs the same way round the circle.
        first = t.add('EDGE_CURVE', ['', edge.args[1], vertex, edge.args[3], edge.args[4]])
        second = t.add('EDGE_CURVE', ['', vertex, edge.args[2], edge.args[3], edge.args[4]])
        for loop in t.of('EDGE_LOOP'):
            items = []
            for ref in loop.args[1]:
                oriented = t.e[ref.id]
                if oriented.args[3] != Ref(edge.id):
                    items.append(ref)
                    continue
                direction_flag = oriented.args[4]
                a = t.add('ORIENTED_EDGE', ['', '*', '*', first, direction_flag])
                b = t.add('ORIENTED_EDGE', ['', '*', '*', second, direction_flag])
                items += [a, b] if direction_flag == Enum('T') else [b, a]
            t.set_args(loop.id, [loop.args[0], items])


def point(t, ref):
    return tuple(float(v) for v in t.e[ref.id].args[1])


def direction(t, ref):
    return tuple(float(v) for v in t.e[ref.id].args[1])


MUTATIONS = {'drop-solid': drop_solid, 'invert-void': invert_void, 'flip-inner-bound': flip_inner_bound,
             'shift-cylinder': shift_cylinder, 'inch-units': inch_units, 'drop-pcurve': drop_pcurve,
             'inflate-uncertainty': inflate_uncertainty, 'forge-volume': forge_volume, 'renumber': renumber,
             'reverse-circles': reverse_circles, 'split-rings': split_rings}


def mutate(control, step_text, manifest):
    """The mutated STEP text and kernel manifest for one control."""
    t = Table(step_text)
    manifest = copy.deepcopy(manifest)
    order = MUTATIONS[control['mutation']](t, manifest)
    return t.text(order), manifest
