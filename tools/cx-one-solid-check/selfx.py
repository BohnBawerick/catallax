"""Whether OpenCASCADE finds a STEP shape running into itself."""
import json, sys

from OCP.BOPAlgo import BOPAlgo_ArgumentCheck
from OCP.STEPControl import STEPControl_Reader

reader = STEPControl_Reader()
if reader.ReadFile(sys.argv[1]) != 1:
    print(json.dumps({"read": False}))
else:
    reader.TransferRoots()
    check = BOPAlgo_ArgumentCheck()
    check.SetShape1(reader.OneShape())
    check.Perform()
    print(json.dumps({"read": True, "faulty": bool(check.HasFaulty())}))
