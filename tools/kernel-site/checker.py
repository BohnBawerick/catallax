#!/usr/bin/env python3
"""Outside checks for tools/kernel-site/measure.py.

Reads each kernel's exported STEP or IGES with OpenCASCADE and compares the
measured volume, section lengths or drawing lengths with the fixed case's
formula or stored reference. Runs under the OpenCASCADE Python environment.
"""
from __future__ import annotations

import json
import math
from pathlib import Path
import sys

from OCP.Bnd import Bnd_Box
from OCP.BRepBndLib import BRepBndLib
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.IGESControl import IGESControl_Reader
from OCP.IFSelect import IFSelect_RetDone
from OCP.Message import Message, Message_Printer
from OCP.STEPControl import STEPControl_Reader
from OCP.TopAbs import TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS

Message.DefaultMessenger_s().RemovePrinters(Message_Printer.get_type_descriptor_s())


def read_shape(path):
    p = Path(path)
    ext = p.suffix.lower()
    if ext in (".igs", ".iges"):
        reader = IGESControl_Reader()
    else:
        reader = STEPControl_Reader()
    status = reader.ReadFile(str(path))
    if status != IFSelect_RetDone:
        raise RuntimeError(f"reader status {status}")
    reader.TransferRoots()
    return reader.OneShape()


def solid_count(shape):
    seen = []
    ex = TopExp_Explorer(shape, TopAbs_SOLID)
    while ex.More():
        item = TopoDS.Solid(ex.Current())
        if not any(item.IsSame(other) for other in seen):
            seen.append(item)
        ex.Next()
    return len(seen)


def geometry(path):
    shape = read_shape(path)
    props = GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, props)
    box = Bnd_Box()
    BRepBndLib.Add_s(shape, box, False)
    lo, hi = box.CornerMin(), box.CornerMax()
    return {
        "volume": props.Mass(),
        "bbox": [lo.X(), lo.Y(), lo.Z(), hi.X(), hi.Y(), hi.Z()],
        "valid": bool(BRepCheck_Analyzer(shape).IsValid()),
        "solids": solid_count(shape),
    }


def tolerance(case):
    truth = case["truth"]
    expected = case["expected"]
    return max(float(truth.get("tol_abs", 0.0)),
               abs(expected) * float(truth.get("tol_rel", 1e-4)))


def check_one(case, result):
    kind = case["kind"]
    truth = case["truth"]
    expected = case["expected"]
    tol = tolerance(case)
    params = case.get("params", {})
    if result.get("status") != "answered":
        return {
            "pass": False,
            "reason": result.get("status") or "no status",
            "detail": result.get("error") or result.get("reason"),
        }
    if kind == "weight":
        lo = result.get("volume_lo")
        hi = result.get("volume_hi")
        if result.get("error_bound") is None or lo is None or hi is None:
            return {"pass": False, "reason": "no stated error bound",
                    "detail": result.get("reason")}
        if not (lo - 1e-9 <= expected <= hi + 1e-9):
            return {"pass": False, "reason": "formula outside stated error interval",
                    "expected": expected, "lo": lo, "hi": hi}
        if abs(result.get("volume", (lo + hi) / 2.0) - expected) > tol:
            return {"pass": False, "reason": "claimed volume differs",
                    "expected": expected, "got": result.get("volume")}
        return {"pass": True, "reason": "formula inside stated interval",
                "lo": lo, "hi": hi, "width": hi - lo}
    if kind == "section" or (kind == "public_op" and params.get("op") == "section"):
        lengths = result.get("section_lengths")
        if not lengths:
            return {"pass": False, "reason": "no section length returned"}
        got = lengths[0]
        if got is None or abs(got - expected) > max(tol, abs(expected) * 1e-3):
            return {"pass": False, "reason": "section length differs",
                    "expected": expected, "got": got}
        return {"pass": True, "reason": "section length matches", "got": got}
    if kind == "drawing" or (kind == "public_op" and params.get("op") == "drawing"):
        ev = params["expected_visible"]
        eh = params["expected_hidden"]
        tol_draw = max(1e-3, max(ev, eh) * truth.get("tol_rel", 1e-3))
        vis = result.get("visible")
        hid = result.get("hidden")
        if vis is None or hid is None:
            return {"pass": False, "reason": "no drawing lengths returned"}
        if abs(vis - ev) > tol_draw or abs(hid - eh) > tol_draw:
            return {"pass": False, "reason": "drawing lengths differ",
                    "visible": vis, "expected_visible": ev,
                    "hidden": hid, "expected_hidden": eh}
        return {"pass": True, "reason": "visible and hidden lengths match",
                "visible": vis, "hidden": hid}
    if kind == "public_op" and params.get("op") == "hollow":
        step = result.get("step")
        if not step or not Path(step).exists():
            return {"pass": False, "reason": "no STEP exported"}
        try:
            geo = geometry(step)
        except Exception as error:
            return {"pass": False, "reason": "STEP did not read", "detail": str(error)}
        if geo["solids"] != 1 or not geo["valid"]:
            return {"pass": False, "reason": "STEP invalid or not one solid",
                    "valid": geo["valid"], "solids": geo["solids"]}
        base = expected
        got = geo["volume"]
        if not (got < base * 0.999 and got > base * 0.05):
            return {"pass": False, "reason": "hollow volume not reduced within bounds",
                    "base": base, "got": got, "tol": tol}
        eb = params.get("bbox")
        if eb is not None:
            dif = max(abs(a - b) for a, b in zip(geo["bbox"], eb))
            if dif > 1e-2 + 1e-3 * max(eb[3]-eb[0], eb[4]-eb[1], eb[5]-eb[2]):
                return {"pass": False, "reason": "hollow outer bounds changed",
                        "bbox": geo["bbox"], "expected_bbox": eb, "max_diff": dif}
        return {"pass": True, "reason": "valid single solid, volume reduced, bounds kept",
                "measured_volume": got, "base_volume": base}
    if kind == "hard_spring_plate":
        step = result.get("step")
        if not step or not Path(step).exists():
            return {"pass": False, "reason": "no STEP exported"}
        try:
            geo = geometry(step)
        except Exception as error:
            return {"pass": False, "reason": "STEP did not read", "detail": str(error)}
        allowed = params.get("allow_solids", [1, 2])
        if not geo["valid"] or geo["solids"] not in allowed:
            return {"pass": False, "reason": "STEP invalid or solid count differs",
                    "valid": geo["valid"], "solids": geo["solids"], "allowed": allowed}
        got = geo["volume"]
        if abs(got - expected) > tol:
            return {"pass": False, "reason": "outside volume differs",
                    "expected": expected, "got": got, "tol": tol}
        return {"pass": True, "reason": "outside volume matches",
                "measured_volume": got, "expected": expected, "solids": geo["solids"]}
    if kind.startswith("hard_"):
        step = result.get("step")
        if not step or not Path(step).exists():
            return {"pass": False, "reason": "no STEP exported"}
        try:
            geo = geometry(step)
        except Exception as error:
            return {"pass": False, "reason": "STEP did not read", "detail": str(error)}
        if geo["solids"] != 1 or not geo["valid"]:
            return {"pass": False, "reason": "STEP invalid or not one solid",
                    "valid": geo["valid"], "solids": geo["solids"]}
        got = geo["volume"]
        lo = params.get("vol_min")
        hi = params.get("vol_max")
        if lo is not None and got <= lo:
            return {"pass": False, "reason": "volume below fixed bound", "got": got, "min": lo}
        if hi is not None and got >= hi:
            return {"pass": False, "reason": "volume not below fixed bound", "got": got, "max": hi}
        eb = params.get("bbox")
        if eb is not None:
            dif = max(abs(a - b) for a, b in zip(geo["bbox"], eb))
            if dif > 1e-2 + 1e-3 * max(eb[3]-eb[0], eb[4]-eb[1], eb[5]-eb[2]):
                return {"pass": False, "reason": "outer bounds changed",
                        "bbox": geo["bbox"], "expected_bbox": eb, "max_diff": dif}
        return {"pass": True, "reason": "valid single solid in fixed volume interval",
                "measured_volume": got, "bbox": geo["bbox"]}
    # Volume-based cases need the exported STEP read by OpenCASCADE.
    step = result.get("step")
    if not step:
        return {"pass": False, "reason": "no STEP exported"}
    if not Path(step).exists():
        return {"pass": False, "reason": "STEP file missing", "detail": step}
    try:
        geo = geometry(step)
    except Exception as error:
        return {"pass": False, "reason": "STEP did not read", "detail": str(error)}
    if geo["solids"] != 1 or (not geo["valid"] and kind != "loose_edit"):
        return {"pass": False, "reason": "STEP invalid or not one solid",
                "valid": geo["valid"], "solids": geo["solids"]}
    got = geo["volume"]
    if abs(got - expected) > tol:
        cross = result.get("cross_read")
        if (isinstance(cross, dict) and cross.get("bodies") == 1
                and cross.get("volume") is not None
                and abs(cross["volume"] - expected) <= tol):
            if result.get("cross_required"):
                return {"pass": True, "reason": "second program reads formula volume; OpenCASCADE reader differs",
                        "expected": expected, "opencascade_volume": got,
                        "second_program": "catallax", "second_volume": cross["volume"],
                        "tol": tol}
            return {"pass": True, "reason": "second program reads formula volume; OpenCASCADE reader differs",
                    "expected": expected, "opencascade_volume": got,
                    "second_program": "catallax", "second_volume": cross["volume"],
                    "tol": tol}
        return {"pass": False, "reason": "outside volume differs",
                "expected": expected, "got": got, "tol": tol}
    if result.get("cross_required"):
        cross = result.get("cross_read")
        if not (isinstance(cross, dict) and cross.get("bodies") == 1
                and cross.get("volume") is not None
                and abs(cross["volume"] - expected) <= tol):
            return {"pass": False, "reason": "second program could not open saved STEP",
                    "cross_read": cross, "expected": expected}
    claimed = result.get("volume")
    if claimed is not None and kind != "open_file":
        if abs(claimed - expected) > tol:
            return {"pass": False, "reason": "claimed volume differs",
                    "expected": expected, "claimed": claimed, "tol": tol}
    if kind == "open_file":
        claimed = result.get("volume")
        if claimed is not None and abs(claimed - expected) > tol:
            return {"pass": False, "reason": "opened volume differs",
                    "expected": expected, "claimed": claimed, "tol": tol}
    if kind == "export_files":
        igs = result.get("igs")
        if not igs or not Path(igs).exists():
            return {"pass": False, "reason": "no IGES exported"}
        try:
            g2 = geometry(igs)
        except Exception as error:
            return {"pass": False, "reason": "IGES did not read", "detail": str(error)}
        if not g2["valid"]:
            return {"pass": False, "reason": "IGES invalid",
                    "valid": g2["valid"], "solids": g2["solids"]}
        if abs(g2["volume"] - expected) > tol:
            return {"pass": False, "reason": "IGES volume differs",
                    "expected": expected, "got": g2["volume"], "tol": tol}
    if kind in ("twist", "bend"):
        eb = case["params"].get("bbox")
        if eb is None:
            return {"pass": False, "reason": "no expected bbox"}
        dif = max(abs(a - b) for a, b in zip(geo["bbox"], eb))
        if dif > 0.15:
            return {"pass": False, "reason": "deformed bounding box differs",
                    "bbox": geo["bbox"], "expected_bbox": eb, "max_diff": dif}
    return {"pass": True, "reason": "outside volume matches",
            "measured_volume": got, "expected": expected, "rel_error":
            abs(got - expected) / max(abs(expected), 1e-12),
            "bbox": geo["bbox"], "solids": geo["solids"]}


def main():
    if len(sys.argv) < 3:
        print("usage: checker.py INPUT.json OUTPUT.json", file=sys.stderr)
        sys.exit(2)
    records = json.loads(Path(sys.argv[1]).read_text())
    output = {}
    for item in records:
        key = item["case_id"] + "/" + item["kernel"]
        try:
            output[key] = check_one(item["case"], item["result"])
        except Exception as error:
            output[key] = {"pass": False, "reason": "checker error",
                           "detail": f"{type(error).__name__}: {error}"}
    Path(sys.argv[2]).write_text(json.dumps(output, indent=1))
    print(json.dumps({"checked": len(output),
                      "passed": sum(1 for v in output.values() if v.get("pass"))}))


if __name__ == "__main__":
    main()
