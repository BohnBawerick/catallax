#!/usr/bin/env python3
"""SolidCraft adapter for tools/kernel-site/measure.py.

Translates one fixed case to a SolidCraft command script, runs the published
CLI, and prints one JSON result. It never imports SolidCraft code.
"""
from __future__ import annotations

import json
import math
import os
from pathlib import Path
import subprocess
import sys
import time

PI = math.pi


def cli_path():
    return os.environ.get("SOLIDCRAFT_CLI", "solidcraft-cli")


def env_for(home):
    home = Path(home)
    for sub in ("config", "data", "cache"):
        (home / sub).mkdir(parents=True, exist_ok=True)
    env = dict(os.environ)
    env.update({
        "SOLIDCRAFT_NO_TELEMETRY": "1",
        "HOME": str(home),
        "XDG_CONFIG_HOME": str(home / "config"),
        "XDG_DATA_HOME": str(home / "data"),
        "XDG_CACHE_HOME": str(home / "cache"),
    })
    return env


def run_script(commands, outdir, home, timeout=180, export_step=False, export_igs=False,
               save=None, extra_args=None, script_name="script.json"):
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    script = outdir / script_name
    script.write_text(json.dumps({"commands": commands}))
    cmd = [cli_path(), "run", str(script), "--results", "--timings"]
    if export_step:
        cmd += ["--out", str(outdir / "part.step")]
    if export_igs:
        cmd += ["--out", str(outdir / "part.igs")]
    if save:
        cmd += ["--save", str(save)]
    if extra_args:
        cmd += list(extra_args)
    started = time.perf_counter()
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout, env=env_for(home))
    except subprocess.TimeoutExpired:
        return {"status": "timeout", "ms": timeout * 1000.0, "stderr": ""}
    wall_ms = (time.perf_counter() - started) * 1000.0
    stdout = proc.stdout.strip()
    stderr = proc.stderr.strip()
    if proc.returncode != 0:
        return {"status": "failed", "ms": wall_ms, "error": (stderr or stdout)[-1200:],
                "stdout": stdout[-800:], "stderr": stderr[-800:]}
    try:
        payload = json.loads(stdout)
    except Exception as error:
        return {"status": "failed", "ms": wall_ms,
                "error": f"could not parse CLI JSON: {error}: {stdout[-800:]}",
                "stderr": stderr[-800:]}
    timings = payload.get("timings", [])
    results = payload.get("results", [])
    total_ms = payload.get("total_ms")
    if total_ms is None:
        total_ms = sum(t.get("ms", 0.0) for t in timings)
    return {"status": "answered", "ms": total_ms, "timings": timings,
            "results": results, "wall_ms": wall_ms, "stderr": stderr}


def measured_volume(results):
    for item in reversed(results):
        if isinstance(item, dict):
            if "total" in item and "volume_mm3" in item["total"]:
                return item["total"]["volume_mm3"]
            bodies = item.get("bodies")
            if isinstance(bodies, list):
                vols = [b.get("volume_mm3") for b in bodies
                        if isinstance(b, dict) and b.get("volume_mm3") is not None]
                if vols:
                    return sum(vols)
    return None


def add_primitive(commands, spec, name="Body1"):
    kind = spec["type"]
    if kind == "box":
        size = spec["size"]
        params = {"length": size[0], "width": size[1], "height": size[2], "body_name": name}
        if "base" in spec:
            params["corner"] = spec["base"]
        if "translation" in spec:
            params["corner"] = spec["translation"]
        commands.append({"command": "solid.box", "params": params})
    elif kind == "cylinder":
        params = {"radius": spec["radius"], "height": spec["height"], "body_name": name}
        if "base" in spec:
            params["base"] = spec["base"]
        if "axis" in spec:
            params["axis"] = spec["axis"]
        commands.append({"command": "solid.cylinder", "params": params})
    elif kind == "sphere":
        params = {"radius": spec["radius"], "body_name": name}
        if "base" in spec:
            params["center"] = spec["base"]
        commands.append({"command": "solid.sphere", "params": params})
    elif kind == "cone":
        params = {"radius": spec["r1"], "top_radius": spec["r2"],
                  "height": spec["height"], "body_name": name}
        if "base" in spec:
            params["base"] = spec["base"]
        commands.append({"command": "solid.cone", "params": params})
    elif kind == "torus":
        params = {"major": spec["major"], "minor": spec["minor"], "body_name": name}
        commands.append({"command": "solid.torus", "params": params})
    else:
        raise ValueError(kind)
    return name


def sketch_plane(z=0.0, origin=None):
    if origin is None:
        origin = [0, 0, z]
    return {"origin": origin, "x_dir": [1, 0, 0], "y_dir": [0, 1, 0]}


def add_sketch_circle(commands, radius, z, name):
    commands.append({"command": "sketch.create", "params": {"plane": sketch_plane(z), "name": name}})
    commands.append({"command": "sketch.circle.center",
                     "params": {"center": [0, 0], "radius": radius}})
    commands.append({"command": "sketch.finish", "params": {}})
    return name


def add_sketch_rect(commands, w, d, z, name, centered=True):
    commands.append({"command": "sketch.create", "params": {"plane": sketch_plane(z), "name": name}})
    if centered:
        commands.append({"command": "sketch.rectangle.center",
                         "params": {"center": [0, 0], "corner": [w / 2.0, d / 2.0]}})
    else:
        commands.append({"command": "sketch.rectangle.two_point",
                         "params": {"p0": [0, 0], "p1": [w, d]}})
    commands.append({"command": "sketch.finish", "params": {}})
    return name


def run_open_preview(src, outdir, home, timeout):
    """Import a file alone and return its body names."""
    res = run_script([{"command": "file.insert_step", "params": {"path": str(src)}}],
                     outdir=outdir, home=home, timeout=timeout, script_name="preview.json")
    if res.get("status") != "answered":
        return res, []
    names = []
    for item in res.get("results", []):
        if isinstance(item, dict):
            for b in item.get("created_bodies") or []:
                names.append(b)
            for b in item.get("bodies") or []:
                if isinstance(b, str):
                    names.append(b)
    return res, names


def parse_dxf_view(path, cx, cy, radius=None):
    """Read visible and hidden line lengths and strokes of one DXF view."""
    raw = Path(path).read_text().splitlines()
    pairs = []
    i = 0
    while i + 1 < len(raw):
        try:
            code = int(raw[i].strip())
        except ValueError:
            i += 1
            continue
        pairs.append((code, raw[i + 1].strip()))
        i += 2
    entities = []
    cur = None
    for code, val in pairs:
        if code == 0:
            if cur is not None:
                entities.append(cur)
            cur = {"type": val, "pairs": []}
        elif cur is not None:
            cur["pairs"].append((code, val))
    if cur is not None:
        entities.append(cur)
    vis = 0.0
    hid = 0.0
    strokes = []
    for entity in entities:
        layer = None
        pts = []
        if entity["type"] == "LWPOLYLINE":
            x = None
            closed = False
            for code, val in entity["pairs"]:
                if code == 8:
                    layer = val
                elif code == 70:
                    closed = bool(int(val) & 1)
                elif code == 10:
                    x = float(val)
                elif code == 20:
                    pts.append((x, float(val)))
            if closed and len(pts) >= 2 and pts[0] != pts[-1]:
                pts.append(pts[0])
        elif entity["type"] == "LINE":
            x0 = y0 = x1 = y1 = None
            for code, val in entity["pairs"]:
                if code == 8:
                    layer = val
                elif code == 10:
                    x0 = float(val)
                elif code == 20:
                    y0 = float(val)
                elif code == 11:
                    x1 = float(val)
                elif code == 21:
                    y1 = float(val)
            if None not in (x0, y0, x1, y1):
                pts = [(x0, y0), (x1, y1)]
        elif entity["type"] == "ARC":
            ax = ay = rad = a0 = a1 = None
            for code, val in entity["pairs"]:
                if code == 8:
                    layer = val
                elif code == 10:
                    ax = float(val)
                elif code == 20:
                    ay = float(val)
                elif code == 40:
                    rad = float(val)
                elif code == 50:
                    a0 = float(val)
                elif code == 51:
                    a1 = float(val)
            if None not in (ax, ay, rad, a0, a1):
                sweep = (a1 - a0) % 360.0
                if sweep == 0.0 and a1 != a0:
                    sweep = 360.0
                n = max(2, int(math.ceil(abs(sweep) / 5.0)))
                pts = [(ax + rad * math.cos(math.radians(a0 + sweep * i / n)),
                        ay + rad * math.sin(math.radians(a0 + sweep * i / n)))
                       for i in range(n + 1)]
        elif entity["type"] == "CIRCLE":
            ax = ay = rad = None
            for code, val in entity["pairs"]:
                if code == 8:
                    layer = val
                elif code == 10:
                    ax = float(val)
                elif code == 20:
                    ay = float(val)
                elif code == 40:
                    rad = float(val)
            if None not in (ax, ay, rad):
                n = max(24, int(math.ceil(2 * math.pi * rad / 1.0)))
                pts = [(ax + rad * math.cos(2 * math.pi * i / n),
                        ay + rad * math.sin(2 * math.pi * i / n))
                       for i in range(n + 1)]
        if len(pts) < 2:
            continue
        if radius is not None and any(abs(px - cx) > radius or abs(py - cy) > radius for px, py in pts):
            continue
        if radius is None:
            if layer == "THIN":
                continue
            if all(-0.2 <= px <= 420.2 and -0.2 <= py <= 297.2 for px, py in pts):
                xs = [p[0] for p in pts]
                ys = [p[1] for p in pts]
                on_rect = (all(abs(px - 10.0) < 0.2 or abs(px - 410.0) < 0.2 for px, py in pts)
                           or all(abs(py - 10.0) < 0.2 or abs(py - 287.0) < 0.2 for px, py in pts))
                near_edge = (max(xs) <= 10.2 or min(xs) >= 409.8
                             or max(ys) <= 10.2 or min(ys) >= 286.8)
                if on_rect or near_edge:
                    continue
        length = sum(math.dist(a, b) for a, b in zip(pts, pts[1:]))
        if layer in ("VISIBLE", "THIN", "OUTLINE"):
            vis += length
            strokes.append({"visibility": "visible", "points": [list(p) for p in pts]})
        elif layer in ("HIDDEN", "DASHED"):
            hid += length
            strokes.append({"visibility": "hidden", "points": [list(p) for p in pts]})
    return vis, hid, strokes


def run_public(spec, out, home, timeout, export_step, measure):
    p = spec["params"]
    op = p["op"]
    src = p["file"]
    if op in ("section", "drawing"):
        prev, names = run_open_preview(src, out, home, timeout)
        if prev.get("status") != "answered":
            return prev
        body = names[0] if names else None
    else:
        prev, names = run_open_preview(src, out, home, timeout)
        if prev.get("status") != "answered":
            return prev
        body = names[0] if names else "Body1"
    cmds = [{"command": "file.insert_step", "params": {"path": src}}]
    if op in ("open", "save"):
        if measure:
            cmds.append({"command": "inspect.measure", "params": {}})
        res = run_script(cmds, outdir=out, home=home, timeout=timeout,
                         export_step=export_step, script_name="public_open.json")
        if res["status"] == "answered":
            vol = measured_volume(res.get("results", []))
            if vol is not None:
                res["volume"] = vol
            if export_step:
                res["step"] = str(out / "part.step")
        return res
    if op == "drill":
        cmds.append({"command": "solid.hole",
                     "params": {"position": p["point"], "diameter": p["diameter"], "body": body}})
    elif op == "slot":
        cmds.append({"command": "solid.box",
                     "params": {"length": p["size"][0], "width": p["size"][1],
                                "height": p["size"][2], "corner": p["corner"], "body_name": "Tool"}})
        cmds.append({"command": "solid.combine",
                     "params": {"target": body, "tools": ["Tool"], "operation": "cut"}})
    elif op == "move_face":
        cmds.append({"command": "solid.offset_face",
                     "params": {"faces": [p["point"]], "distance": 1.0, "body": body}})
    elif op in ("round_edge", "round_rim"):
        cmds.append({"command": "solid.fillet",
                     "params": {"edges": [p["point"]], "radius": 1.0, "body": body}})
    elif op == "hollow":
        cmds.append({"command": "solid.shell",
                     "params": {"body": body, "faces": [p["point"]],
                                "thickness": float(p.get("thickness", 1.0))}})
    elif op == "mirror_unite":
        cmds.append({"command": "solid.mirror",
                     "params": {"bodies": [body], "combine": True,
                                "plane": {"origin": p["plane"]["point"],
                                          "normal": p["plane"]["normal"]}}})
    elif op == "section":
        planes = [{"plane": p["plane"]}]
        cmds.append({"command": "inspect.section.curves",
                     "params": {"bodies": [body], "planes": planes}})
        res = run_script(cmds, outdir=out, home=home, timeout=timeout, script_name="public_section.json")
        if res["status"] == "answered":
            def loop_length(loop):
                total = 0.0
                for seg in loop.get("segments", []):
                    pts = seg.get("polyline")
                    if pts and len(pts) > 1:
                        total += sum(math.dist(a, b) for a, b in zip(pts, pts[1:]))
                    elif "a" in seg and "b" in seg:
                        total += math.dist(seg["a"], seg["b"])
                return total
            lengths = []
            for item in res.get("results", []):
                if isinstance(item, dict) and "bodies" in item:
                    for b in item["bodies"]:
                        if isinstance(b, dict):
                            for pl in b.get("planes", []):
                                total = 0.0
                                for region in pl.get("regions", []):
                                    total += loop_length(region.get("outer", {}))
                                    for hole in region.get("holes", []):
                                        total += loop_length(hole)
                                lengths.append(total)
            if lengths:
                res["section_lengths"] = lengths
        return res
    elif op == "drawing":
        dxf_path = out / "drawing.dxf"
        cmds += [
            {"command": "drawing.create",
             "params": {"name": "Drawing", "standard_views": False,
                        "omit_first_sheet_title_block": True}},
            {"command": "drawing.view.base",
             "params": {"sheet": "Sheet 1", "view": "iso_back_right", "position_mm": [100, 100],
                        "scale": "1:1", "visual_style": "visible_hidden"}},
            {"command": "drawing.export",
             "params": {"sheet": "Sheet 1", "format": "dxf", "path": str(dxf_path)}},
        ]
        res = run_script(cmds, outdir=out, home=home, timeout=timeout, script_name="public_drawing.json")
        if res["status"] == "answered" and dxf_path.exists():
            vis, hid, strokes = parse_dxf_view(dxf_path, 0.0, 0.0, None)
            res["visible"] = vis
            res["hidden"] = hid
            res["strokes"] = strokes
        return res
    else:
        return {"status": "failed", "error": "unknown public op " + op}
    if measure:
        cmds.append({"command": "inspect.measure", "params": {}})
    res = run_script(cmds, outdir=out, home=home, timeout=timeout,
                     export_step=export_step, script_name="public_" + op + ".json")
    if res["status"] == "answered":
        vol = measured_volume(res.get("results", []))
        if vol is not None:
            res["volume"] = vol
        if export_step:
            res["step"] = str(out / "part.step")
    return res


def run_hard(spec, out, home, timeout, export_step, measure):
    kind = spec["kind"]
    p = spec.get("params", {})
    cmds = []
    if kind == "hard_corner_three_radii":
        cmds.append({"command": "solid.box", "params": {"length": 20, "width": 20, "height": 20,
                                                       "corner": [0, 0, 0], "body_name": "Body1"}})
        cmds.append({"command": "solid.fillet",
                     "params": {"edges": [[10, 0, 0], [0, 10, 0], [0, 0, 10]],
                                "radius": 1.0, "edge_radii": [1.0, 2.0, 3.0],
                                "tangent_chain": False, "body": "Body1"}})
    elif kind == "hard_hollow_rounded":
        cmds.append({"command": "solid.box", "params": {"length": 40, "width": 30, "height": 20,
                                                       "corner": [0, 0, 0], "body_name": "Body1"}})
        cmds.append({"command": "solid.fillet",
                     "params": {"edges": [[0, 0, 10], [40, 0, 10], [0, 30, 10], [40, 30, 10]],
                                "radius": 2.0, "body": "Body1"}})
        cmds.append({"command": "solid.shell",
                     "params": {"body": "Body1", "faces": [[20, 15, 20]], "thickness": 1.5}})
    elif kind == "hard_draft_after_round":
        cmds.append({"command": "solid.box", "params": {"length": 30, "width": 20, "height": 10,
                                                       "corner": [0, 0, 0], "body_name": "Body1"}})
        cmds.append({"command": "solid.fillet",
                     "params": {"edges": [[15, 0, 10]], "radius": 2.0, "body": "Body1"}})
        cmds.append({"command": "solid.draft",
                     "params": {"body": "Body1", "faces": [[15, 20, 5]], "pull": [0, 0, 1],
                                "neutral": {"origin": [0, 0, 0], "normal": [0, 0, 1]},
                                "angle": 5.0}})
    elif kind == "hard_freeform_hole_round":
        cmds += [
            {"command": "sketch.create", "params": {"plane": "XY", "name": "Profile"}},
            {"command": "sketch.line", "params": {"points": [[0, 0], [20, 0]]}},
            {"command": "sketch.spline.control_point",
             "params": {"points": [[20, 0], [20, 10], [0, 10], [0, 0]], "degree": 3}},
            {"command": "sketch.finish", "params": {}},
            {"command": "solid.extrude", "params": {"sketch": "Profile", "distance": 10}},
            {"command": "solid.hole", "params": {"position": [10, 3, 10], "diameter": 4, "body": "Body1"}},
            {"command": "solid.fillet", "params": {"edges": [[0, 0, 5]], "radius": 1.0, "body": "Body1"}},
        ]
    elif kind == "hard_spring_plate":
        cmds += [
            {"command": "solid.box", "params": {"length": 60, "width": 60, "height": 4,
                                                "corner": [-30, -30, 0], "body_name": "Plate"}},
            {"command": "solid.cylinder", "params": {"radius": 11, "height": 6,
                                                     "base": [0, 0, -1], "body_name": "Tool"}},
            {"command": "solid.combine", "params": {"target": "Plate", "tools": ["Tool"], "operation": "cut"}},
            {"command": "solid.coil",
             "params": {"diameter": 16, "turns": 4, "pitch": 4, "section": "circular",
                        "section_size": 3.0, "end_cut": "square", "base": [0, 0, -6],
                        "axis": "Z", "body_name": "Spring"}},
            {"command": "solid.combine", "params": {"target": "Plate", "tools": ["Spring"], "operation": "join"}},
        ]
    else:
        return {"status": "failed", "error": "unknown hard kind " + kind}
    if measure:
        cmds.append({"command": "inspect.measure", "params": {}})
    res = run_script(cmds, outdir=out, home=home, timeout=timeout,
                     export_step=export_step, script_name=kind + ".json")
    if res["status"] == "answered":
        vol = measured_volume(res.get("results", []))
        if vol is not None:
            res["volume"] = vol
        if export_step:
            res["step"] = str(out / "part.step")
    return res


def run_case(spec, outdir, home, timeout=180):
    kind = spec["kind"]
    p = spec.get("params", {})
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    export_step = bool(spec.get("_export_step"))
    measure = bool(spec.get("_measure"))
    if kind == "public_op":
        return run_public(spec, out, home, timeout, export_step, measure)
    if kind.startswith("hard_"):
        return run_hard(spec, out, home, timeout, export_step, measure)
    cmds = []

    if kind == "open_timer":
        res = run_script([
            {"command": "file.insert_step", "params": {"path": p["source"]}},
        ], outdir=out, home=home, timeout=timeout, script_name="open.json")
        if res["status"] == "answered":
            timings = res.get("timings", [])
            res["open_ms"] = timings[0]["ms"] if timings else res["ms"]
        return res

    if kind == "open_file":
        cmds = [{"command": "file.insert_step", "params": {"path": p["source"]}}]
        if measure:
            cmds.append({"command": "inspect.measure", "params": {}})
        res = run_script(cmds, outdir=out, home=home, timeout=timeout,
                         export_step=export_step, script_name="open.json")
        if res["status"] == "answered":
            vol = measured_volume(res.get("results", []))
            if vol is not None:
                res["volume"] = vol
            timings = res.get("timings", [])
            if timings:
                res["open_ms"] = timings[0]["ms"]
            if export_step:
                res["step"] = str(out / "part.step")
        return res

    if kind in ("export_files", "weight", "save"):
        add_primitive(cmds, p["solid"], "Body1")
        if measure or kind == "weight":
            cmds.append({"command": "inspect.measure", "params": {}})
        fmt = p.get("format", "step")
        timing = bool(spec.get("_timing"))
        if timing and kind == "save":
            cmd_fmt = "step" if fmt == "step" else "iges"
            path = out / ("part.step" if cmd_fmt == "step" else "part.igs")
            cmds.append({"command": "file.export",
                         "params": {"path": str(path), "format": cmd_fmt}})
        exported = bool(spec.get("_export_step"))
        res = run_script(cmds, outdir=out, home=home, timeout=timeout,
                         export_step=(exported and (kind != "save" or fmt == "step") and not timing),
                         export_igs=(exported and (kind == "export_files" or (kind == "save" and fmt == "iges")) and not timing),
                         script_name="build.json")
        if kind == "save" and res["status"] == "answered":
            # The save job names its one format explicitly.
            if fmt == "step" and export_step:
                res["step"] = str(out / "part.step")
            if fmt == "iges" and export_step:
                res["igs"] = str(out / "part.igs")
        if res["status"] == "answered":
            vol = measured_volume(res.get("results", []))
            if vol is not None:
                res["volume"] = vol
            if kind == "weight":
                res["error_bound"] = None
                res["reason"] = "inspect.measure returns a value with no error bound"
            if export_step:
                if kind == "export_files":
                    res["step"] = str(out / "part.step")
                    res["igs"] = str(out / "part.igs")
        return res

    if kind == "loose_edit":
        src = p["file"]
        prev, names = run_open_preview(src, out, home, timeout)
        if prev.get("status") != "answered":
            return prev
        body = names[0] if names else None
        cmds = [{"command": "file.insert_step", "params": {"path": src}}]
        if p["op"] == "cylinder_cut":
            tool = {"command": "solid.cylinder",
                    "params": {"radius": p["radius"], "height": p["height"], "body_name": "Tool"}}
            if "pose" in p:
                # Quaternion -> axis direction; the translation is base.
                q = p["pose"]["rotation"]
                w, x, y, z = [float(v) for v in q]
                n = math.sqrt(w*w + x*x + y*y + z*z)
                w, x, y, z = w/n, x/n, y/n, z/n
                dx = 2 * (x * z + w * y)  # rotation of local z
                dy = 2 * (y * z - w * x)
                dz = 1 - 2 * (x * x + y * y)
                tool["params"].update({
                    "axis": [dx, dy, dz],
                    "base": p["pose"]["translation"],
                })
            else:
                tool["params"].update({"base": p["base"], "axis": p["axis"]})
            cmds.append(tool)
        elif p["op"] == "box_cut":
            cmds.append({"command": "solid.box",
                         "params": {"length": p["size"][0], "width": p["size"][1],
                                    "height": p["size"][2], "corner": p["translation"],
                                    "body_name": "Tool"}})
        else:
            raise ValueError(p["op"])
        if body:
            cmds.append({"command": "solid.combine",
                         "params": {"target": body, "tools": ["Tool"], "operation": "cut"}})
        else:
            return {"status": "failed", "error": "import produced no body name"}
        if measure:
            cmds.append({"command": "inspect.measure", "params": {}})
        res = run_script(cmds, outdir=out, home=home, timeout=timeout,
                         export_step=export_step, script_name="edit.json")
        if res["status"] == "answered":
            vol = measured_volume(res.get("results", []))
            if vol is not None:
                res["volume"] = vol
            if export_step:
                res["step"] = str(out / "part.step")
        return res

    if kind == "move_face":
        src = p["file"]
        prev, names = run_open_preview(src, out, home, timeout)
        if prev.get("status") != "answered":
            return prev
        body = names[0] if names else None
        cmds = [{"command": "file.insert_step", "params": {"path": src}}]
        params = {"faces": [p["point"]], "distance": p["by"]}
        if body:
            params["body"] = body
        cmds.append({"command": "solid.offset_face", "params": params})
        if measure:
            cmds.append({"command": "inspect.measure", "params": {}})
        res = run_script(cmds, outdir=out, home=home, timeout=timeout,
                         export_step=export_step, script_name="move.json")
        if res["status"] == "answered":
            vol = measured_volume(res.get("results", []))
            if vol is not None:
                res["volume"] = vol
            if export_step:
                res["step"] = str(out / "part.step")
        return res

    if kind == "boolean_cut":
        add_primitive(cmds, p["base"], "Body1")
        add_primitive(cmds, p["tool"], "Tool")
        cmds.append({"command": "solid.combine",
                     "params": {"target": "Body1", "tools": ["Tool"], "operation": "cut"}})
        if measure:
            cmds.append({"command": "inspect.measure", "params": {}})
        res = run_script(cmds, outdir=out, home=home, timeout=timeout,
                         export_step=export_step, script_name="cut.json")
        if res["status"] == "answered":
            vol = measured_volume(res.get("results", []))
            if vol is not None:
                res["volume"] = vol
            if export_step:
                res["step"] = str(out / "part.step")
        return res

    if kind == "boolean_union":
        add_primitive(cmds, p["a"], "Body1")
        add_primitive(cmds, p["b"], "Body2")
        cmds.append({"command": "solid.combine",
                     "params": {"target": "Body1", "tools": ["Body2"], "operation": "join"}})
        if measure:
            cmds.append({"command": "inspect.measure", "params": {}})
        res = run_script(cmds, outdir=out, home=home, timeout=timeout,
                         export_step=export_step, script_name="union.json")
        if res["status"] == "answered":
            vol = measured_volume(res.get("results", []))
            if vol is not None:
                res["volume"] = vol
            if export_step:
                res["step"] = str(out / "part.step")
        return res

    if kind == "hole":
        add_primitive(cmds, p["base"], "Body1")
        for hole in p["holes"]:
            params = {"position": hole["position"], "diameter": hole["diameter"],
                      "body": "Body1"}
            if hole["depth"] != "through":
                params["depth"] = hole["depth"]
            cmds.append({"command": "solid.hole", "params": params})
        if measure:
            cmds.append({"command": "inspect.measure", "params": {}})
        res = run_script(cmds, outdir=out, home=home, timeout=timeout,
                         export_step=export_step, script_name="hole.json")
        if res["status"] == "answered":
            vol = measured_volume(res.get("results", []))
            if vol is not None:
                res["volume"] = vol
            if export_step:
                res["step"] = str(out / "part.step")
        return res

    if kind == "fillet":
        base_spec = p["base"]
        if base_spec == "l_block":
            add_primitive(cmds, {"type": "box", "size": [20, 20, 5]}, "Body1")
            add_primitive(cmds, {"type": "box", "size": [20, 5, 10]}, "Body2")
            cmds.append({"command": "solid.combine",
                         "params": {"target": "Body1", "tools": ["Body2"], "operation": "join"}})
        else:
            add_primitive(cmds, base_spec, "Body1")
        mode = p.get("mode", "constant")
        if mode == "g2":
            steps = [{"edges": p["edges"], "radius": p["radius"]}]
        else:
            steps = p.get("steps") or [{"edges": p["edges"], "radius": p["radius"]}]
        for step in steps:
            picks = []
            if step["edges"] == "all":
                size = base_spec["size"]
                L, W, H = size
                picks = [[L/2, 0, 0], [L/2, W, 0], [L/2, 0, H], [L/2, W, H],
                         [0, W/2, 0], [L, W/2, 0], [0, W/2, H], [L, W/2, H],
                         [0, 0, H/2], [0, W, H/2], [L, 0, H/2], [L, W, H/2]]
            else:
                for e in step["edges"]:
                    if "midpoint" in e:
                        picks.append(e["midpoint"])
                    elif e.get("kind") == "cyl_rim":
                        picks.append([base_spec["radius"], 0, e["z"]])
            params = {"edges": picks}
            if mode == "variable":
                params.update({"type": "variable", "radius": p["radius"][0],
                               "radius2": p["radius"][1], "start": step["edges"][0]["start"]})
            elif mode == "g2":
                params.update({"type": "curvature", "radius": step["radius"]})
            else:
                params["radius"] = step["radius"]
            if "body" in step:
                params["body"] = step["body"]
            cmds.append({"command": "solid.fillet", "params": params})
        if measure:
            cmds.append({"command": "inspect.measure", "params": {}})
        res = run_script(cmds, outdir=out, home=home, timeout=timeout,
                         export_step=export_step, script_name="fillet.json")
        if res["status"] == "answered":
            vol = measured_volume(res.get("results", []))
            if vol is not None:
                res["volume"] = vol
            if export_step:
                res["step"] = str(out / "part.step")
        return res

    if kind == "shell":
        base = p["base"]
        add_primitive(cmds, base, "Body1")
        points = []
        if base["type"] == "box":
            L, W, H = base["size"]
            for name in p["open"]:
                if name == "top":
                    points.append([L/2, W/2, H])
                elif name == "x_max":
                    points.append([L, W/2, H/2])
        else:
            if "top" in p["open"]:
                points.append([0, 0, base["height"]])
        cmds.append({"command": "solid.shell",
                     "params": {"body": "Body1", "faces": points, "thickness": p["thickness"]}})
        if measure:
            cmds.append({"command": "inspect.measure", "params": {}})
        res = run_script(cmds, outdir=out, home=home, timeout=timeout,
                         export_step=export_step, script_name="shell.json")
        if res["status"] == "answered":
            vol = measured_volume(res.get("results", []))
            if vol is not None:
                res["volume"] = vol
            if export_step:
                res["step"] = str(out / "part.step")
        return res

    if kind == "thicken":
        w = p["width"]; h = p["height"]; t = p["thickness"]
        cmds += [
            {"command": "sketch.create", "params": {"plane": "XY", "name": "SheetSketch"}},
            {"command": "sketch.line", "params": {"points": [[0, 0], [w, 0]]}},
            {"command": "sketch.finish", "params": {}},
            {"command": "surface.extrude",
             "params": {"sketch": "SheetSketch", "curves": ["l1"], "distance": h, "body_name": "Sheet"}},
            {"command": "surface.thicken",
             "params": {"bodies": ["Sheet"], "thickness": t, "body_name": "Slab"}},
            {"command": "solid.remove", "params": {"bodies": ["Sheet"]}},
        ]
        if measure:
            cmds.append({"command": "inspect.measure", "params": {"bodies": ["Slab"]}})
        res = run_script(cmds, outdir=out, home=home, timeout=timeout,
                         export_step=export_step, script_name="thicken.json")
        if res["status"] == "answered":
            vol = measured_volume(res.get("results", []))
            if vol is not None:
                res["volume"] = vol
            if export_step:
                res["step"] = str(out / "part.step")
        return res

    if kind == "taper":
        cmds.append({"command": "sketch.create", "params": {"plane": "XY", "name": "Profile"}})
        if p["profile"] == "rect":
            w, d = p["size"]
            cmds.append({"command": "sketch.rectangle.center",
                         "params": {"center": [0, 0], "corner": [w/2, d/2]}})
        else:
            cmds.append({"command": "sketch.circle.center",
                         "params": {"center": [0, 0], "radius": p["radius"]}})
        cmds.append({"command": "sketch.finish", "params": {}})
        taper = p["angle"] if p["outward"] else -p["angle"]
        cmds.append({"command": "solid.extrude",
                     "params": {"sketch": "Profile", "distance": p["height"], "taper": taper}})
        if measure:
            cmds.append({"command": "inspect.measure", "params": {}})
        res = run_script(cmds, outdir=out, home=home, timeout=timeout,
                         export_step=export_step, script_name="taper.json")
        if res["status"] == "answered":
            vol = measured_volume(res.get("results", []))
            if vol is not None:
                res["volume"] = vol
            if export_step:
                res["step"] = str(out / "part.step")
        return res

    if kind == "loft":
        sketch_names = []
        for index, sec in enumerate(p["sections"]):
            name = f"Sec{index+1}"
            if sec["type"] == "circle":
                add_sketch_circle(cmds, sec["radius"], sec["z"], name)
            else:
                add_sketch_rect(cmds, sec["size"][0], sec["size"][1], sec["z"], name)
            sketch_names.append(name)
        cmds.append({"command": "solid.loft",
                     "params": {"sections": [{"sketch": n} for n in sketch_names]}})
        if measure:
            cmds.append({"command": "inspect.measure", "params": {}})
        res = run_script(cmds, outdir=out, home=home, timeout=timeout,
                         export_step=export_step, script_name="loft.json")
        if res["status"] == "answered":
            vol = measured_volume(res.get("results", []))
            if vol is not None:
                res["volume"] = vol
            if export_step:
                res["step"] = str(out / "part.step")
        return res

    if kind == "sweep_line":
        w, d = p["size"]
        cmds += [
            {"command": "sketch.create", "params": {"plane": "XY", "name": "Profile"}},
            {"command": "sketch.rectangle.center",
             "params": {"center": [0, 0], "corner": [w/2, d/2]}},
            {"command": "sketch.finish", "params": {}},
            {"command": "sketch.create",
             "params": {"plane": {"origin": [0, 0, 0], "x_dir": [1, 0, 0], "y_dir": [0, 0, 1]},
                        "name": "Path"}},
            {"command": "sketch.line", "params": {"points": [[0, 0], [0, p["length"]]]}},
            {"command": "sketch.finish", "params": {}},
            {"command": "solid.sweep",
             "params": {"sketch": "Profile", "path_sketch": "Path", "path": ["l1"]}},
        ]
        if measure:
            cmds.append({"command": "inspect.measure", "params": {}})
        res = run_script(cmds, outdir=out, home=home, timeout=timeout,
                         export_step=export_step, script_name="sweep_line.json")
        if res["status"] == "answered":
            vol = measured_volume(res.get("results", []))
            if vol is not None:
                res["volume"] = vol
            if export_step:
                res["step"] = str(out / "part.step")
        return res

    if kind == "sweep_arc":
        R = p["arc_radius"]; w = p["width"]; h = p["height"]; ang = p["angle_deg"]
        cmds += [
            {"command": "sketch.create", "params": {"plane": "XY", "name": "Path"}},
            {"command": "sketch.arc.center_point",
             "params": {"center": [0, 0], "start": [R, 0], "sweep": ang}},
            {"command": "sketch.finish", "params": {}},
            {"command": "sketch.create",
             "params": {"plane": {"origin": [R, 0, 0], "x_dir": [1, 0, 0], "y_dir": [0, 0, 1]},
                        "name": "Profile"}},
            {"command": "sketch.rectangle.center",
             "params": {"center": [0, 0], "corner": [w / 2.0, h / 2.0]}},
            {"command": "sketch.finish", "params": {}},
            {"command": "solid.sweep",
             "params": {"sketch": "Profile", "path_sketch": "Path", "path": ["a1"]}},
        ]
        if measure:
            cmds.append({"command": "inspect.measure", "params": {}})
        res = run_script(cmds, outdir=out, home=home, timeout=timeout,
                         export_step=export_step, script_name="sweep_arc.json")
        if res["status"] == "answered":
            vol = measured_volume(res.get("results", []))
            if vol is not None:
                res["volume"] = vol
            if export_step:
                res["step"] = str(out / "part.step")
        return res

    if kind == "spring":
        R = p["radius"]; r = p["wire_radius"]; turns = p["turns"]; pitch = p["pitch"]
        cmds.append({"command": "solid.coil",
                     "params": {"diameter": 2 * R, "turns": turns, "pitch": pitch,
                                "section": "circular", "section_size": 2 * r,
                                "end_cut": "square", "base": [0, 0, 0], "axis": "Z"}})
        if measure:
            cmds.append({"command": "inspect.measure", "params": {}})
        res = run_script(cmds, outdir=out, home=home, timeout=timeout,
                         export_step=export_step, script_name="spring.json")
        if res["status"] == "answered":
            vol = measured_volume(res.get("results", []))
            if vol is not None:
                res["volume"] = vol
            if export_step:
                res["step"] = str(out / "part.step")
        return res

    if kind == "helix_rib":
        R = p["radius"]; w = p["width"]; h = p["height"]; turns = p["turns"]; pitch = p["pitch"]
        z0 = 2.0
        cmds += [
            {"command": "sketch.create",
             "params": {"plane": {"origin": [0, 0, 0], "x_dir": [1, 0, 0], "y_dir": [0, 0, 1]},
                        "name": "Rib"}},
            {"command": "sketch.line",
             "params": {"points": [[R, z0], [R + w, z0], [R + w, z0 + h], [R, z0 + h]],
                        "closed": True}},
            {"command": "sketch.finish", "params": {}},
            {"command": "solid.coil",
             "params": {"sketch": "Rib", "turns": turns, "pitch": pitch,
                        "axis": "Z", "base": [0, 0, 0]}},
        ]
        if measure:
            cmds.append({"command": "inspect.measure", "params": {}})
        res = run_script(cmds, outdir=out, home=home, timeout=timeout,
                         export_step=export_step, script_name="rib.json")
        if res["status"] == "answered":
            vol = measured_volume(res.get("results", []))
            if vol is not None:
                res["volume"] = vol
            if export_step:
                res["step"] = str(out / "part.step")
        return res

    if kind == "freeform_extrude":
        if p["variant"] == 1:
            ctrl = [[20, 0], [20, 10], [0, 10], [0, 0]]
            degree = 3
        elif p["variant"] == 2:
            ctrl = [[20, 0], [20, 15], [0, 15], [0, 0]]
            degree = 3
        else:
            ctrl = [[20, 0], [10, 12], [0, 0]]
            degree = 2
        cmds += [
            {"command": "sketch.create", "params": {"plane": "XY", "name": "Profile"}},
            {"command": "sketch.line", "params": {"points": [[0, 0], [20, 0]]}},
            {"command": "sketch.spline.control_point",
             "params": {"points": ctrl, "degree": degree}},
            {"command": "sketch.finish", "params": {}},
            {"command": "solid.extrude",
             "params": {"sketch": "Profile", "distance": p["height"]}},
        ]
        if measure:
            cmds.append({"command": "inspect.measure", "params": {}})
        res = run_script(cmds, outdir=out, home=home, timeout=timeout,
                         export_step=export_step, script_name="freeform.json")
        if res["status"] == "answered":
            vol = measured_volume(res.get("results", []))
            if vol is not None:
                res["volume"] = vol
            if export_step:
                res["step"] = str(out / "part.step")
        return res

    if kind == "freeform_ellipse_loft":
        names = []
        for index, sec in enumerate(p["sections"]):
            name = f"Ell{index+1}"
            z = sec["z"]
            cmds += [
                {"command": "sketch.create", "params": {"plane": sketch_plane(z), "name": name}},
                {"command": "sketch.ellipse",
                 "params": {"center": [0, 0], "major": [sec["semi_a"], 0],
                            "minor_radius": sec["semi_b"]}},
                {"command": "sketch.finish", "params": {}},
            ]
            names.append(name)
        cmds.append({"command": "solid.loft",
                     "params": {"sections": [{"sketch": n} for n in names]}})
        if measure:
            cmds.append({"command": "inspect.measure", "params": {}})
        res = run_script(cmds, outdir=out, home=home, timeout=timeout,
                         export_step=export_step, script_name="ellipse_loft.json")
        if res["status"] == "answered":
            vol = measured_volume(res.get("results", []))
            if vol is not None:
                res["volume"] = vol
            if export_step:
                res["step"] = str(out / "part.step")
        return res

    if kind == "freeform_bezier_loft":
        sc = p["scale"]; h = p["height"]
        names = []
        for idx, (scale, z) in enumerate(((1.0, 0.0), (sc, h))):
            name = f"Arch{idx+1}"
            cmds += [
                {"command": "sketch.create", "params": {"plane": sketch_plane(z), "name": name}},
                {"command": "sketch.line", "params": {"points": [[0, 0], [20 * scale, 0]]}},
                {"command": "sketch.spline.control_point",
                 "params": {"points": [[20 * scale, 0], [20 * scale, 10 * scale],
                                       [0, 10 * scale], [0, 0]], "degree": 3}},
                {"command": "sketch.finish", "params": {}},
            ]
            names.append(name)
        cmds.append({"command": "solid.loft",
                     "params": {"sections": [{"sketch": n} for n in names]}})
        if measure:
            cmds.append({"command": "inspect.measure", "params": {}})
        res = run_script(cmds, outdir=out, home=home, timeout=timeout,
                         export_step=export_step, script_name="bezier_loft.json")
        if res["status"] == "answered":
            vol = measured_volume(res.get("results", []))
            if vol is not None:
                res["volume"] = vol
            if export_step:
                res["step"] = str(out / "part.step")
        return res

    if kind == "section":
        add_primitive(cmds, p["base"], "Body1")
        planes = [{"plane": {"origin": pl["origin"], "normal": pl["normal"]}}
                  for pl in p["planes"]]
        cmds.append({"command": "inspect.section.curves",
                     "params": {"bodies": ["Body1"], "planes": planes}})
        res = run_script(cmds, outdir=out, home=home, timeout=timeout,
                         script_name="section.json")
        if res["status"] == "answered":
            lengths = []
            def loop_length(loop):
                total = 0.0
                segs = loop.get("segments", []) if isinstance(loop, dict) else []
                for seg in segs:
                    pts = seg.get("polyline")
                    if pts and len(pts) > 1:
                        total += sum(math.dist(a, b) for a, b in zip(pts, pts[1:]))
                    elif "a" in seg and "b" in seg:
                        total += math.dist(seg["a"], seg["b"])
                return total
            for item in res.get("results", []):
                if not isinstance(item, dict) or "bodies" not in item:
                    continue
                for body in item["bodies"]:
                    if not isinstance(body, dict):
                        continue
                    for plane in body.get("planes", []):
                        total = 0.0
                        for region in plane.get("regions", []):
                            total += loop_length(region.get("outer", {}))
                            for hole in region.get("holes", []):
                                total += loop_length(hole)
                        lengths.append(total)
            if lengths:
                res["section_lengths"] = lengths
        return res

    if kind == "drawing":
        add_primitive(cmds, p["base"], "Body1")
        dxf_path = out / "drawing.dxf"
        cmds += [
            {"command": "drawing.create",
             "params": {"name": "Drawing", "standard_views": False,
                        "omit_first_sheet_title_block": True}},
            {"command": "drawing.view.base",
             "params": {"sheet": "Sheet 1", "view": "iso_back_right", "position_mm": [100, 100],
                        "scale": "1:1", "visual_style": "visible_hidden"}},
            {"command": "drawing.export",
             "params": {"sheet": "Sheet 1", "format": "dxf", "path": str(dxf_path)}},
        ]
        res = run_script(cmds, outdir=out, home=home, timeout=timeout,
                         script_name="drawing.json")
        if res["status"] == "answered" and dxf_path.exists():
            vis, hid, strokes = parse_dxf_view(dxf_path, 100.0, 100.0, 60.0)
            res["visible"] = vis
            res["hidden"] = hid
            res["strokes"] = strokes
        return res

    if kind == "weight":
        add_primitive(cmds, p["solid"], "Body1")
        cmds.append({"command": "inspect.measure", "params": {}})
        res = run_script(cmds, outdir=out, home=home, timeout=timeout,
                         script_name="weight.json")
        if res["status"] == "answered":
            vol = measured_volume(res.get("results", []))
            if vol is not None:
                res["volume"] = vol
            res["error_bound"] = None
            res["reason"] = "inspect.measure returns a value with no error bound"
        return res

    if kind in ("twist", "bend"):
        return {"status": "not_expressible",
                "reason": "SolidCraft has no bend or twist command; Morph is a different operation"}

    if kind == "edit20":
        w = p["width"]
        cmds += [
            {"command": "parameters.add", "params": {"name": "W", "expression": f"{w} mm"}},
            {"command": "sketch.create", "params": {"plane": "XY", "name": "Plate"}},
            {"command": "sketch.rectangle.center",
             "params": {"center": [0, 0], "corner": ["W / 2", 20]}},
            {"command": "sketch.finish", "params": {}},
            {"command": "solid.extrude", "params": {"sketch": "Plate", "distance": 10}},
        ]
        # 18 holes on a 6 x 3 grid inside the plate: x = -22 .. 28 (5 mm inset).
        for i in range(6):
            for j in range(3):
                x = -25 + 10 * i
                y = -10 + 10 * j
                cmds.append({"command": "solid.hole",
                             "params": {"position": [x, y, 10], "diameter": 4,
                                        "body": "Body1"}})
        if measure:
            cmds.append({"command": "inspect.measure", "params": {}})
        if spec.get("_timing"):
            cmds.append({"command": "parameters.change",
                         "params": {"name": "W", "expression": f"{p['edited_width']} mm"}})
        res = run_script(cmds, outdir=out, home=home, timeout=timeout,
                         export_step=export_step, script_name="edit20.json")
        if res["status"] == "answered":
            vol = measured_volume(res.get("results", []))
            if vol is not None:
                res["volume"] = vol
            timings = res.get("timings", [])
            if spec.get("_timing") and timings:
                res["edit_ms"] = timings[-1].get("ms")
                res["ms"] = res["edit_ms"]
        return res

    raise ValueError(f"unknown kind {kind}")


def main():
    if len(sys.argv) < 4:
        print("usage: solidcraft_runner.py SPEC.json OUTDIR HOME", file=sys.stderr)
        sys.exit(2)
    spec = json.loads(Path(sys.argv[1]).read_text())
    try:
        result = run_case(spec, sys.argv[2], sys.argv[3])
    except Exception as error:
        result = {"status": "failed", "error": f"{type(error).__name__}: {error}"}
    print(json.dumps(result))


if __name__ == "__main__":
    main()
