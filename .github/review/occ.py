import sys
from OCP.STEPControl import STEPControl_Reader
from OCP.IFSelect import IFSelect_RetDone
from OCP.TopExp import TopExp_Explorer
from OCP.TopAbs import TopAbs_SOLID
from OCP.GProp import GProp_GProps
from OCP.BRepGProp import BRepGProp
from OCP.BRepCheck import BRepCheck_Analyzer
import os, json
for path in sys.argv[1:]:
    r = STEPControl_Reader()
    if r.ReadFile(path) != IFSelect_RetDone:
        print("O", json.dumps({"file": os.path.basename(path), "error": "read"}), flush=True)
        continue
    r.TransferRoots()
    ex = TopExp_Explorer(r.OneShape(), TopAbs_SOLID)
    solids = []
    while ex.More():
        s = ex.Current()
        v, a = GProp_GProps(), GProp_GProps()
        BRepGProp.VolumeProperties_s(s, v)
        BRepGProp.SurfaceProperties_s(s, a)
        solids.append([v.Mass(), a.Mass(), BRepCheck_Analyzer(s).IsValid()])
        ex.Next()
    print("O", json.dumps({"file": os.path.basename(path), "solids": solids}), flush=True)
