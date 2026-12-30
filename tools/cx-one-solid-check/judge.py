"""Volume, validity and face count of one STEP or IGES file, from OpenCASCADE."""
import json
import sys

from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.IGESControl import IGESControl_Reader
from OCP.STEPControl import STEPControl_Reader
from OCP.TopAbs import TopAbs_ShapeEnum as SE
from OCP.TopExp import TopExp_Explorer


def measure(path):
    reader = IGESControl_Reader() if path.lower().endswith((".igs", ".iges")) else STEPControl_Reader()
    if reader.ReadFile(path) != 1:
        return {"read": False}
    reader.TransferRoots()
    shape = reader.OneShape()
    props = GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, props, 1e-7)
    count = 0
    explorer = TopExp_Explorer(shape, SE.TopAbs_FACE)
    while explorer.More():
        count += 1
        explorer.Next()
    return {
        "read": True,
        "volume": props.Mass(),
        "valid": bool(BRepCheck_Analyzer(shape).IsValid()),
        "faces": count,
    }


for path in sys.argv[1:]:
    try:
        found = measure(path)
    except Exception as error:
        found = {"read": False, "error": f"{type(error).__name__}: {error}"[:120]}
    found["path"] = path
    print(json.dumps(found), flush=True)
