"""Compares written results with OpenCASCADE's volumes."""
import json, sys, os, glob
from OCP.STEPControl import STEPControl_Reader
from OCP.GProp import GProp_GProps
from OCP.BRepGProp import BRepGProp
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.TopExp import TopExp_Explorer
from OCP.TopAbs import TopAbs_SOLID
def main(jobs, out, id):
    j = json.load(open(jobs)); V0 = j["volume"]
    for job in j["jobs"]:
        p = "%s/%s.%s.step" % (out, id, job["name"])
        if not os.path.exists(p): continue
        rd = STEPControl_Reader(); rd.ReadFile(p); rd.TransferRoots(); s = rd.OneShape()
        v = 0.0; e = TopExp_Explorer(s, TopAbs_SOLID)
        while e.More():
            g = GProp_GProps(); BRepGProp.VolumeProperties_s(e.Current(), g, 1e-6); v += g.Mass(); e.Next()
        print(json.dumps(dict(id=id, job=job["name"], occt=job["volume"], occt_valid=job["valid"], ours=v, rel=(v - job["volume"]) / (job["volume"] or 1e-9), change=(v - job["volume"]) / (abs(job["volume"] - V0) or 1), valid=BRepCheck_Analyzer(s).IsValid())))
main(*sys.argv[1:4])
