#!/usr/bin/env python3
"""Read the files step_assembly.rs writes with OpenCASCADE's XDE reader.

usage: python step_assembly_readback.py DIRECTORY
"""
from pathlib import Path
import math
import sys

from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.IFSelect import IFSelect_RetDone
from OCP.STEPCAFControl import STEPCAFControl_Reader
from OCP.TCollection import TCollection_ExtendedString
from OCP.TDataStd import TDataStd_Name
from OCP.TDF import TDF_Label
from OCP.TDocStd import TDocStd_Document
from OCP.XCAFDoc import XCAFDoc_DocumentTool, XCAFDoc_ShapeTool
from OCP.collections import Sequence_TDF_Label
from OCP.gp import gp_Pnt, gp_Trsf

PLATE, PIN = "J\u00f6rg's plate", "\u00d84 pin"
RIG = {
    "/Base": (PLATE, (0, 0, 0)),
    "/Left bracket": ("Bracket", (-25, 0, 5)),
    "/Left bracket/Foot": (PLATE, (-25, 0, 5)),
    "/Left bracket/Pin A": (PIN, (-33, 8, 10)),
    "/Left bracket/Pin B": (PIN, (-33, 30, 10)),
    "/Right bracket": ("Bracket", (25, 0.5, 5)),
    "/Right bracket/Foot": (PLATE, (25, 0.5, 5)),
    "/Right bracket/Pin A": (PIN, (30, 8.5, 13)),
    "/Right bracket/Pin B": (PIN, (30, 30.5, 13)),
    "/Loose pin": (PIN, (1.25, -7, 30)),
}


def name(label):
    attribute = TDataStd_Name()
    assert label.FindAttribute(TDataStd_Name.GetID_s(), attribute)
    return attribute.Get().ToExtString()


def walk(label, path, motion, found, parts):
    components = Sequence_TDF_Label()
    XCAFDoc_ShapeTool.GetComponents_s(label, components)
    for i in range(1, components.Length() + 1):
        component = components.Value(i)
        definition = TDF_Label()
        assert XCAFDoc_ShapeTool.GetReferredShape_s(component, definition)
        world = gp_Trsf()
        world.Multiply(motion)
        world.Multiply(XCAFDoc_ShapeTool.GetLocation_s(component).Transformation())
        origin = gp_Pnt().Transformed(world)
        here = f"{path}/{name(component)}"
        found[here] = (name(definition), (origin.X(), origin.Y(), origin.Z()))
        if XCAFDoc_ShapeTool.IsAssembly_s(definition):
            walk(definition, here, world, found, parts)
        else:
            properties = GProp_GProps()
            BRepGProp.VolumeProperties_s(XCAFDoc_ShapeTool.GetShape_s(definition), properties)
            parts[name(definition)] = properties.Mass()


def read(path):
    reader = STEPCAFControl_Reader()
    reader.SetNameMode(True)
    assert reader.ReadFile(str(path)) == IFSelect_RetDone
    document = TDocStd_Document(TCollection_ExtendedString("BinXCAF"))
    assert reader.Transfer(document)
    shapes = XCAFDoc_DocumentTool.ShapeTool_s(document.Main())
    roots = Sequence_TDF_Label()
    shapes.GetFreeShapes(roots)
    assert roots.Length() == 1
    found, parts = {}, {}
    walk(roots.Value(1), "", gp_Trsf(), found, parts)
    return found, parts


def main():
    directory = Path(sys.argv[1])
    for filename in ("rig.step", "rig-again.step"):
        found, parts = read(directory / filename)
        assert found.keys() == RIG.keys(), found
        for path, (definition, origin) in RIG.items():
            assert found[path][0] == definition, (path, found[path])
            assert math.dist(found[path][1], origin) < 1e-7, (path, found[path])
        assert math.isclose(parts[PLATE], 6000, rel_tol=1e-9)
        assert math.isclose(parts[PIN], 48 * math.pi, rel_tol=1e-9)
        print(f"{filename}: ten occurrences of two parts and a subassembly used twice")
    _, parts = read(directory / "mixed.step")
    assert math.isclose(parts["Inch plate"], 6000 * 25.4**3, rel_tol=1e-9), parts
    print("mixed.step: the inch plate keeps its size in a millimetre assembly")


if __name__ == "__main__":
    main()
