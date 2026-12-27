#!/usr/bin/env python3
"""Make STEP parts with holes drilled at random in known places.

Usage: make_parts.py FOLDER COUNT [--seed N]

Each part is a plate, disc, rod, cone, ball or a ball pulled out of round.
Each hole starts on whatever face is there, up to 30 degrees off square to it,
and is plain, blind, pointed, counterbored, countersunk, cut by a ring groove or
tapered down to a drilled end. Every other part has
all its faces and edges rewritten as splines. FOLDER/truth.jsonl lists the holes
for judge.py --truth. Install cadquery-ocp.
"""
import argparse
import json
import math
from pathlib import Path
import random

from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCP.BRepBuilderAPI import BRepBuilderAPI_GTransform, BRepBuilderAPI_NurbsConvert
from OCP.BRepPrimAPI import (BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCone, BRepPrimAPI_MakeCylinder,
                             BRepPrimAPI_MakeSphere)
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.IFSelect import IFSelect_RetDone
from OCP.STEPControl import STEPControl_AsIs, STEPControl_Writer
from OCP.TopAbs import TopAbs_SHELL
from OCP.gp import gp_Ax2, gp_Dir, gp_GTrsf, gp_Pnt

from judge import add, cross, explore, solids, unit


def egg():
    """A ball of 30 pulled to 30, 39 and 21, which makes its surface a spline."""
    pull = gp_GTrsf()
    pull.SetValue(2, 2, 1.3)
    pull.SetValue(3, 3, 0.7)
    return BRepBuilderAPI_GTransform(BRepPrimAPI_MakeSphere(30).Shape(), pull, True).Shape()


def bases(rng):
    """A body with places on it: a point, the way out, and the way through."""
    kind = rng.choice(['plate', 'disc', 'rod', 'cone', 'ball', 'egg'])
    up = (0, 0, 1)
    grid = [(x, y) for x in (10, 25, 40, 50) for y in (10, 30)]
    if kind == 'plate':
        return kind, BRepPrimAPI_MakeBox(60, 40, 15).Shape(), [((x, y, 15), up, 15) for x, y in grid]
    if kind == 'egg':
        return kind, egg(), [
            (place, unit(place), 42)
            for place in ((30, 0, 0), (-30, 0, 0), (0, 39, 0), (0, -39, 0), (0, 0, 21), (0, 0, -21))]
    if kind == 'ball':
        spots = [unit((math.cos(a), math.sin(a), 0.4)) for a in (0, 1.3, 2.6, 3.9, 5.2)]
        return kind, BRepPrimAPI_MakeSphere(30).Shape(), [
            (tuple(30 * x for x in spot), spot, 60) for spot in spots]
    if kind == 'disc':
        ring = [(28 * math.cos(a), 28 * math.sin(a), 15) for a in (0, 1.2, 2.5, 3.8, 5.0)]
        return kind, BRepPrimAPI_MakeCylinder(40, 15).Shape(), [
            (place, up, 15) for place in [(0, 0, 15), *ring]]
    if kind == 'rod':
        return kind, BRepPrimAPI_MakeCylinder(15, 100).Shape(), [
            ((15 * math.cos(a), 15 * math.sin(a), z), (math.cos(a), math.sin(a), 0), 30)
            for z, a in ((14, 0.3), (38, 2.0), (62, 4.1), (86, 5.5))]
    lean = unit((30, 0, 15))
    return kind, BRepPrimAPI_MakeCone(40, 10, 60).Shape(), [
        ((25 * math.cos(a), 25 * math.sin(a), 30),
         (lean[0] * math.cos(a), lean[0] * math.sin(a), lean[2]), 40)
        for a in (0, 1.6, 3.1, 4.7)]


def volume(shape):
    found = GProp_GProps()
    (getattr(BRepGProp, 'VolumeProperties_s', None) or BRepGProp.VolumeProperties)(shape, found)
    return found.Mass()


def make(rng):
    kind, body, spots = bases(rng)
    truth = []
    for place, out, thick in rng.sample(spots, rng.randint(1, len(spots))):
        radius = rng.uniform(1, 2.5)
        side = unit(cross(out, (0.3, 0.5, 0.8)))
        angle, turn = math.radians(rng.choice([0, 0, rng.uniform(5, 30)])), rng.uniform(0, 6.28)
        tilt = add(tuple(math.cos(turn) * x for x in side), cross(out, side), math.sin(turn))
        axis = unit(add(tuple(-math.cos(angle) * x for x in out), tilt, math.sin(angle)))
        form = rng.choice(['through', 'blind', 'pointed', 'counterbored', 'countersunk', 'grooved', 'tapered'])
        # Rods, cones and balls are drilled short of their middles.
        through = form == 'through' and thick <= 15
        deep = 4 * thick if through else 0.6 * min(thick, 15) + 2
        start = add(place, axis, -20)
        frame = gp_Ax2(gp_Pnt(*start), gp_Dir(*axis))
        tool = BRepPrimAPI_MakeCylinder(frame, radius, 20 + deep).Shape()
        # Radius at the start, slope, where the wall ends, whether it goes
        # through, and its depth where both ends are square to it.
        walls = [[radius, 0.0, 20 + deep, through, 15 if through else deep]]
        if form == 'pointed':
            end = gp_Ax2(gp_Pnt(*add(start, axis, 20 + deep)), gp_Dir(*axis))
            tool = BRepAlgoAPI_Fuse(tool, BRepPrimAPI_MakeCone(end, radius, 0, 0.6 * radius).Shape()).Shape()
        elif form == 'counterbored':
            wide = radius * 1.8
            sunk = wide * math.tan(angle) + 3
            tool = BRepAlgoAPI_Fuse(tool, BRepPrimAPI_MakeCylinder(frame, wide, 20 + sunk).Shape()).Shape()
            walls[0][4] = deep - sunk
            walls.append([wide, 0.0, 20 + sunk, False, sunk])
        elif form == 'countersunk':
            reach = 20 + radius * (1 + math.tan(angle))
            sink = BRepPrimAPI_MakeCone(frame, radius + reach, radius, reach).Shape()
            tool = BRepAlgoAPI_Fuse(tool, sink).Shape()
            walls[0][4] = deep - (reach - 20)
        elif form == 'grooved':
            at = gp_Ax2(gp_Pnt(*add(start, axis, 22 + radius * math.tan(angle))), gp_Dir(*axis))
            tool = BRepAlgoAPI_Fuse(tool, BRepPrimAPI_MakeCylinder(at, 1.3 * radius, 0.8).Shape()).Shape()
        elif form == 'tapered':
            lean, end = 0.05, 26
            taper = BRepPrimAPI_MakeCone(frame, radius + lean * end, radius, end).Shape()
            tool = BRepAlgoAPI_Fuse(tool, taper).Shape()
            walls[0][4] = deep - 6
            walls.append([radius + lean * end, -lean, end, True, 6])
        cut = BRepAlgoAPI_Cut(body, tool).Shape()
        # A cut now and then keeps the plug and drops the part, or shuts the
        # hole up inside it. Leave that out.
        shells = sum(1 for _ in explore(cut, TopAbs_SHELL))
        if shells != 1 or not 0.5 * volume(body) < volume(cut) < volume(body):
            continue
        body = cut
        square = angle == 0 and kind in ('plate', 'disc')
        for size, slope, end, open_both, depth in walls:
            truth.append({'point': start, 'axis': axis, 'radius': size, 'slope': slope,
                          'low': 10.0, 'high': end, 'form': form, 'base': kind,
                          'through': open_both, 'depth': depth if square else None})
    return body, truth


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('folder', type=Path)
    parser.add_argument('count', type=int)
    parser.add_argument('--seed', type=int, default=1)
    args = parser.parse_args()
    args.folder.mkdir(parents=True, exist_ok=True)
    with open(args.folder / 'truth.jsonl', 'w', encoding='utf-8') as out:
        for index in range(args.count):
            body, truth = make(random.Random(args.seed * 1_000_003 + index))
            if index % 2:
                body = BRepBuilderAPI_NurbsConvert(body, True).Shape()
            path = args.folder / f'part-{index:04}.step'
            writer = STEPControl_Writer()
            writer.Transfer(body, STEPControl_AsIs)
            if writer.Write(str(path)) != IFSelect_RetDone:
                raise SystemExit(f'{path} was not written')
            # Some bodies are written wrongly. What reads back must be the part.
            back = solids(str(path))
            if len(back) != 1 or abs(volume(back[0]) / volume(body) - 1) > 1e-3:
                path.unlink()
                continue
            out.write(json.dumps({'file': str(path), 'holes': truth}) + '\n')


if __name__ == '__main__':
    main()
