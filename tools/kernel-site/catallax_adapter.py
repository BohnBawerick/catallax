#!/usr/bin/env python3
"""Catallax adapter for tools/kernel-site/measure.py.

Builds fixed case recipes, calls the existing Catallax command-line programs
(catallax-verify, guard_probe, site_probe) and returns their results. It does
not implement kernel geometry.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import time

PI = math.pi


def q(text):
    return str(text)


def pose(translation=(0, 0, 0), rotation=None):
    return {
        "rotation": rotation or ["1", "0", "0", "0"],
        "translation": [q(v) for v in translation],
    }


def block(size, id="b", translation=(0, 0, 0)):
    return {"id": id, "op": "block", "size": [q(v) for v in size],
            "pose": pose(translation)}


def cylinder(radius, height, id="c", translation=(0, 0, 0), rotation=None):
    return {"id": id, "op": "cylinder", "radius": q(radius), "height": q(height),
            "pose": pose(translation, rotation)}


def sphere(radius, id="s", translation=(0, 0, 0)):
    return {"id": id, "op": "sphere", "radius": q(radius), "pose": pose(translation)}


def cone(r1, r2, height, id="c", translation=(0, 0, 0)):
    return {"id": id, "op": "cone", "base_radius": q(r1), "top_radius": q(r2),
            "height": q(height), "pose": pose(translation)}


def torus(major, minor, id="t", translation=(0, 0, 0)):
    return {"id": id, "op": "torus", "major": q(major), "minor": q(minor),
            "pose": pose(translation)}


def primitive(spec, id="b"):
    kind = spec["type"]
    if kind == "box":
        return block(spec["size"], id, spec.get("base", spec.get("translation", (0, 0, 0))))
    if kind == "cylinder":
        # Catallax cylinder axis is +z from its pose origin.
        return cylinder(spec["radius"], spec["height"], id,
                        spec.get("base", (0, 0, 0)))
    if kind == "sphere":
        return sphere(spec["radius"], id, spec.get("base", (0, 0, 0)))
    if kind == "cone":
        return cone(spec["r1"], spec["r2"], spec["height"], id,
                    spec.get("base", (0, 0, 0)))
    if kind == "torus":
        return torus(spec["major"], spec["minor"], id)
    raise ValueError(kind)


def recipe(name, steps, result, version=4):
    return {"format": f"catallax-recipe/{version}", "name": name, "steps": steps,
            "result": result}


def sketch_rect(id, w, d, z=0.0, start=(0, 0)):
    x0, y0 = start
    return {"id": id, "op": "sketch",
            "plane": pose((0, 0, z)),
            "loops": [[
                {"kind": "line", "id": "a", "to": [q(x0 + w), q(y0)]},
                {"kind": "line", "id": "b", "to": [q(x0 + w), q(y0 + d)]},
                {"kind": "line", "id": "c", "to": [q(x0), q(y0 + d)]},
                {"kind": "line", "id": "d", "to": [q(x0), q(y0)]},
            ]]}


def sketch_circle(id, radius, z=0.0, centre=(0, 0), plane_pose=None):
    return {"id": id, "op": "sketch",
            "plane": plane_pose or pose((0, 0, z)),
            "loops": [[{"kind": "circle", "id": "a",
                        "centre": [q(centre[0]), q(centre[1])],
                        "radius": q(radius)}]]}


CORPUS_IDS = {
    "round-const-rim": "cylinder-rim",
    "round-var-linear": "variable-linear",
    "round-var-zero": "variable-zero-end",
    "corners-box-all": "box-all",
    "corners-top-loop": "box-mitre",
    "corners-l-concave": "l-concave",
    "corners-unequal-mitres": "unequal-mitres",
    "corners-narrow-mitres": "narrow-mitres",
}


def corpus_recipe(root, corpus_id):
    for line in (Path(root) / "parts/fillets/cases.jsonl").read_text().splitlines():
        if not line.strip():
            continue
        row = json.loads(line)
        if row.get("id") == corpus_id:
            return row["recipe"]
    raise KeyError(corpus_id)


def import_step(p):
    return {"id": "part", "op": "import_step",
            "file": {"name": p["model_id"] + ".step", "sha256": p["sha256"]},
            "pose": pose()}


def public_recipe(case):
    p = case["params"]
    op = p["op"]
    steps = [import_step(p)]
    result = "part"
    if op == "drill":
        steps.append({"id": "h", "op": "hole", "target": "part",
                      "at": [{"id": "h0", "point": [q(v) for v in p["point"]],
                              "direction": [q(v) for v in p["direction"]]}],
                      "diameter": q(p["diameter"]), "depth": "through", "tip": "flat"})
        result = "h"
    elif op == "slot":
        steps.append({"id": "tool", "op": "block",
                      "size": [q(v) for v in p["size"]],
                      "pose": pose(tuple(p["corner"]))})
        steps.append({"id": "cut", "op": "boolean", "kind": "subtract",
                      "target": "part", "tool": "tool"})
        result = "cut"
    elif op in ("round_edge", "round_rim"):
        if p.get("face_keys"):
            refs = [{"step": "part", "role": {"imported": {"key": k}}} for k in p["face_keys"]]
            edges = [{"between": refs}]
        else:
            edges = [{"between": [{"step": "part"}, {"step": "part"}],
                      "near": [q(v) for v in p["point"]]}]
        steps.append({"id": "round", "op": "fillet", "body": "part",
                      "radius": q(1.0), "edges": edges})
        result = "round"
    elif op == "hollow":
        steps.append({"id": "shell", "op": "shell", "body": "part",
                      "thickness": q(p.get("thickness", 1.0)),
                      "open": [{"near": [q(v) for v in p["point"]]}]})
        result = "shell"
    elif op == "mirror_unite":
        steps.append({"id": "mirror", "op": "mirror", "body": "part",
                      "plane": {"point": [q(v) for v in p["plane"]["point"]],
                                "normal": [q(v) for v in p["plane"]["normal"]]},
                      "keep_original": True})
        result = "mirror"
    return recipe("public_" + op, steps, result, 5)


def hard_recipe(case):
    kind = case["kind"]
    p = case["params"]
    if kind == "hard_corner_three_radii":
        steps = [
            block([20, 20, 20], "b"),
            {"id": "f1", "op": "fillet", "body": "b", "radius": "1",
             "edges": [{"between": [{"step": "b", "role": {"side": {"segment": "x_min"}}},
                                     {"step": "b", "role": {"side": {"segment": "y_min"}}}],
                        "near": ["0", "0", "10"]}]},
            {"id": "f2", "op": "fillet", "body": "f1", "radius": "2",
             "edges": [{"between": [{"step": "b", "role": "start"},
                                     {"step": "b", "role": {"side": {"segment": "y_min"}}}],
                        "near": ["10", "0", "0"]}]},
            {"id": "f3", "op": "fillet", "body": "f2", "radius": "3",
             "edges": [{"between": [{"step": "b", "role": "start"},
                                     {"step": "b", "role": {"side": {"segment": "x_min"}}}],
                        "near": ["0", "10", "0"]}]},
        ]
        return recipe("hard_corner", steps, "f3", 5)
    if kind == "hard_hollow_rounded":
        edges = [{"between": [{"step": "b", "role": {"side": {"segment": a}}},
                              {"step": "b", "role": {"side": {"segment": c}}}]}
                 for a, c in (("x_min", "y_min"), ("x_max", "y_min"),
                              ("x_min", "y_max"), ("x_max", "y_max"))]
        steps = [
            block([40, 30, 20], "b"),
            {"id": "r", "op": "fillet", "body": "b", "radius": "2", "edges": edges},
            {"id": "s", "op": "shell", "body": "r", "thickness": "1.5",
             "open": [{"near": ["20", "15", "20"]}]},
        ]
        return recipe("hard_hollow", steps, "s", 5)
    if kind == "hard_draft_after_round":
        steps = [
            block([30, 20, 10], "b"),
            {"id": "r", "op": "fillet", "body": "b", "radius": "2",
             "edges": [{"between": [{"step": "b", "role": "end"},
                                     {"step": "b", "role": {"side": {"segment": "y_min"}}}],
                        "near": ["15", "0", "10"]}]},
            {"id": "d", "op": "draft", "body": "r",
             "faces": [{"face": {"step": "b", "role": {"side": {"segment": "y_max"}}}}],
             "pull": ["0", "0", "1"],
             "neutral": {"point": ["0", "0", "0"], "normal": ["0", "0", "1"]},
             "angle": "5"},
        ]
        return recipe("hard_draft", steps, "d", 5)
    if kind == "hard_freeform_hole_round":
        steps = [
            {"id": "p", "op": "sketch", "plane": pose(),
             "loops": [[
                 {"kind": "line", "id": "bottom", "to": ["20", "0"]},
                 {"kind": "bezier", "id": "arch",
                  "controls": [["20", "10"], ["0", "10"]], "to": ["0", "0"]},
             ]]},
            {"id": "e", "op": "extrude", "profile": "p", "distance": "10"},
            {"id": "h", "op": "hole", "target": "e",
             "at": [{"id": "h0", "point": ["10", "3", "10"],
                     "direction": ["0", "0", "-1"]}],
             "diameter": "4", "depth": "through", "tip": "flat"},
            {"id": "f", "op": "fillet", "body": "h", "radius": "1",
             "edges": [{"between": [{"step": "e", "role": {"side": {"segment": "bottom"}}},
                                    {"step": "e", "role": {"side": {"segment": "arch"}}}],
                        "near": ["0", "0", "5"]}]},
        ]
        return recipe("hard_freeform", steps, "f", 5)
    if kind == "hard_spring_plate":
        steps = [
            block([60, 60, 4], "plate", (-30, -30, 0)),
            cylinder(11, 6, "tool", (0, 0, -1)),
            {"id": "hole", "op": "boolean", "kind": "subtract",
             "target": "plate", "tool": "tool"},
            {"id": "profile", "op": "sketch",
             "plane": {"rotation": ["1", "1", "0", "0"], "translation": ["0", "0", "0"]},
             "loops": [[{"kind": "circle", "id": "wire",
                          "centre": ["8", "-6"], "radius": "1.5"}]]},
            {"id": "path", "op": "path", "start": ["8", "0", "-6"],
             "segments": [{"kind": "helix", "id": "coil",
                           "centre": ["0", "0", "-6"], "axis": ["0", "0", "1"],
                           "angle": q(360 * 4), "rise": q(4 * 4)}]},
            {"id": "spring", "op": "sweep", "profile": "profile", "path": "path",
             "orientation": "rotation_minimising"},
            {"id": "all", "op": "boolean", "kind": "union",
             "target": "hole", "tool": "spring"},
        ]
        return recipe("hard_spring_plate", steps, "all", 5)
    raise ValueError(kind)


def build_recipe(case, root):
    cid = case["id"]
    kind = case["kind"]
    p = case["params"]
    if cid in CORPUS_IDS:
        return corpus_recipe(root, CORPUS_IDS[cid])
    if kind == "public_op":
        return public_recipe(case)
    if kind.startswith("hard_"):
        return hard_recipe(case)
    if kind == "boolean_cut":
        base = primitive(p["base"], "b")
        tool = primitive(p["tool"], "t")
        return recipe("cut", [base, tool,
                              {"id": "j", "op": "boolean", "kind": "subtract",
                               "target": "b", "tool": "t"}], "j")
    if kind == "boolean_union":
        a = primitive(p["a"], "a")
        b = primitive(p["b"], "b")
        return recipe("union", [a, b,
                                {"id": "j", "op": "boolean", "kind": "union",
                                 "target": "a", "tool": "b"}], "j")
    if kind == "hole":
        base = primitive(p["base"], "b")
        ats = []
        for i, hole in enumerate(p["holes"]):
            ats.append({"id": f"h{i}", "point": [q(v) for v in hole["position"]],
                        "direction": [q(v) for v in hole.get("direction", [0, 0, -1])]})
        depth = p["holes"][0]["depth"]
        depth_value = "through" if depth == "through" else {"blind": q(depth)}
        hole = {"id": "h", "op": "hole", "target": "b", "at": ats,
                "diameter": q(p["holes"][0]["diameter"]),
                "depth": depth_value,
                "tip": "flat"}
        return recipe("hole", [base, hole], "h")
    if kind == "fillet":
        base = p["base"]
        if base == "l_block":
            steps = [block([20, 20, 5], "base"), block([20, 5, 10], "wall"),
                     {"id": "j", "op": "boolean", "kind": "union", "target": "base", "tool": "wall"},
                     {"id": "r", "op": "fillet", "body": "j", "radius": "1",
                      "edges": [{"between": [{"step": "base", "role": "end"},
                                             {"step": "wall", "role": {"side": {"segment": "y_max"}}}]}]}]
            return recipe("l", steps, "r", 4)
        base_step = primitive(base, "b")
        mode = p.get("mode", "constant")
        if mode == "g2":
            edge = p["edges"][0]["roles"]
            fstep = {"id": "r", "op": "fillet_g2", "body": "b", "radius": q(p["radius"]),
                     "edges": [{"between": [
                         {"step": "b", "role": edge[0]["role"]},
                         {"step": "b", "role": edge[1]["role"]}]}]}
            return recipe("g2", [base_step, fstep], "r", 5)
        if mode == "variable":
            e = p["edges"][0]
            r1, r2 = p["radius"]
            # The corpus recipe's edge direction: x_max at z=top, from y_min.
            edge = {"between": [
                {"step": "b", "role": "end"},
                {"step": "b", "role": {"side": {"segment": "x_max"}}}]}
            frm = {"faces": [
                {"step": "b", "role": "end"},
                {"step": "b", "role": {"side": {"segment": "x_max"}}},
                {"step": "b", "role": {"side": {"segment": "y_min"}}}]}
            fstep = {"id": "r", "op": "fillet_variable", "body": "b",
                     "edges": [{"edge": edge, "from": frm,
                                "radius": {"kind": "linear", "start": q(r1), "end": q(r2)}}]}
            return recipe("variable", [base_step, fstep], "r", 5)
        edges = []
        if p["edges"] == "all":
            edges = "all"
        else:
            for e in p["edges"]:
                if "roles" in e and e["roles"]:
                    edges.append({"between": [
                        {"step": "b", "role": e["roles"][0]["role"]},
                        {"step": "b", "role": e["roles"][1]["role"]}]})
                elif "kind" in e and e["kind"] == "cyl_rim":
                    edges.append({"between": [
                        {"step": "b", "role": "end"},
                        {"step": "b", "role": {"side": {"segment": "wall"}}}]})
        fstep = {"id": "r", "op": "fillet", "body": "b", "radius": q(p["radius"]),
                 "edges": edges}
        return recipe("fillet", [base_step, fstep], "r", 4)
    if kind == "shell":
        base = primitive(p["base"], "b")
        if p["base"]["type"] == "box":
            if "top" in p["open"]:
                ref = {"face": {"step": "b", "role": "end"}}
            else:
                ref = {"face": {"step": "b", "role": {"side": {"segment": "x_max"}}}}
        else:
            ref = {"face": {"step": "b", "role": "end"}}
        step = {"id": "s", "op": "shell", "body": "b", "thickness": q(p["thickness"]),
                "open": [ref]}
        return recipe("shell", [base, step], "s", 4)
    if kind == "thicken":
        b = block([p["width"], p["height"], 1], "b")
        step = {"id": "th", "op": "thicken", "body": "b",
                "faces": [{"face": {"step": "b", "role": "end"}}],
                "thickness": q(p["thickness"]), "side": "front"}
        return recipe("thicken", [b, step], "th", 4)
    if kind == "taper":
        if p["profile"] == "rect":
            w, d = p["size"]
            sk = sketch_rect("p", w, d, 0.0)
        else:
            sk = sketch_circle("p", p["radius"], 0.0)
        angle = -p["angle"] if p["outward"] else p["angle"]
        step = {"id": "e", "op": "extrude_tapered", "profile": "p",
                "distance": q(p["height"]), "angle": q(angle)}
        return recipe("taper", [sk, step], "e", 4)
    if kind == "loft":
        steps = []
        sections = []
        for i, sec in enumerate(p["sections"]):
            name = f"s{i}"
            if sec["type"] == "circle":
                steps.append(sketch_circle(name, sec["radius"], sec["z"]))
                sections.append({"profile": name, "start": ["a"]})
            else:
                steps.append(sketch_rect(name, sec["size"][0], sec["size"][1], sec["z"],
                                         start=(-sec["size"][0]/2, -sec["size"][1]/2)))
                sections.append({"profile": name, "start": ["a"]})
        steps.append({"id": "l", "op": "loft", "sections": sections, "shape": "ruled"})
        return recipe("loft", steps, "l", 4)
    if kind == "sweep_line":
        w, d = p["size"]
        sk = sketch_rect("p", w, d, 0.0, start=(-w/2, -d/2))
        path = {"id": "path", "op": "path", "start": ["0", "0", "0"],
                "segments": [{"kind": "line", "id": "line", "to": ["0", "0", q(p["length"])]}]}
        sweep = {"id": "body", "op": "sweep", "profile": "p", "path": "path",
                 "orientation": "fixed"}
        return recipe("sweep_line", [sk, path, sweep], "body", 4)
    if kind == "sweep_arc":
        R = p["arc_radius"]; w = p["width"]; h = p["height"]
        sk = {"id": "p", "op": "sketch",
              "plane": {"rotation": ["1", "1", "0", "0"], "translation": ["0", "0", "0"]},
              "loops": [[
                  {"kind": "line", "id": "a", "to": [q(R - w / 2), q(-h / 2)]},
                  {"kind": "line", "id": "b", "to": [q(R + w / 2), q(-h / 2)]},
                  {"kind": "line", "id": "c", "to": [q(R + w / 2), q(h / 2)]},
                  {"kind": "line", "id": "d", "to": [q(R - w / 2), q(h / 2)]},
              ]]}
        path = {"id": "path", "op": "path", "start": [q(R), "0", "0"],
                "segments": [{"kind": "arc", "id": "arc", "centre": ["0", "0", "0"],
                              "to": ["0", q(R), "0"], "axis": ["0", "0", "1"]}]}
        sweep = {"id": "body", "op": "sweep", "profile": "p", "path": "path",
                 "orientation": "rotation_minimising"}
        return recipe("sweep_arc", [sk, path, sweep], "body", 4)
    if kind == "spring":
        R = p["radius"]; r = p["wire_radius"]; turns = p["turns"]; pitch = p["pitch"]
        sk = {"id": "profile", "op": "sketch",
              "plane": {"rotation": ["1", "1", "0", "0"], "translation": ["0", "0", "0"]},
              "loops": [[{"kind": "circle", "id": "wire", "centre": [q(R), "2.5"],
                          "radius": q(r)}]]}
        path = {"id": "path", "op": "path", "start": [q(R), "0", "2.5"],
                "segments": [{"kind": "helix", "id": "coil",
                              "centre": ["0", "0", "2.5"], "axis": ["0", "0", "1"],
                              "angle": q(360 * turns), "rise": q(pitch * turns)}]}
        sweep = {"id": "spring", "op": "sweep", "profile": "profile", "path": "path",
                 "orientation": "rotation_minimising"}
        return recipe("spring", [sk, path, sweep], "spring", 5)
    if kind == "helix_rib":
        R = p["radius"]; w = p["width"]; h = p["height"]; turns = p["turns"]; pitch = p["pitch"]
        sk = {"id": "profile", "op": "sketch",
              "plane": {"rotation": ["1", "1", "0", "0"], "translation": ["0", "0", "0"]},
              "loops": [[
                  {"kind": "line", "id": "a", "to": [q(R), "0"]},
                  {"kind": "line", "id": "b", "to": [q(R + w), "0"]},
                  {"kind": "line", "id": "c", "to": [q(R + w), q(h)]},
                  {"kind": "line", "id": "d", "to": [q(R), q(h)]},
              ]]}
        zc = h / 2.0
        path = {"id": "path", "op": "path", "start": [q(R + w / 2), "0", q(zc)],
                "segments": [{"kind": "helix", "id": "helix",
                              "centre": ["0", "0", q(zc)], "axis": ["0", "0", "1"],
                              "angle": q(360 * turns), "rise": q(pitch * turns)}]}
        sweep = {"id": "rib", "op": "sweep", "profile": "profile", "path": "path",
                 "orientation": "screw"}
        return recipe("rib", [sk, path, sweep], "rib", 6)
    if kind == "freeform_extrude":
        if p["variant"] == 1:
            ctrl = [["20", "10"], ["0", "10"]]
        elif p["variant"] == 2:
            ctrl = [["20", "15"], ["0", "15"]]
        else:
            ctrl = [["10", "12"]]
        sk = {"id": "profile", "op": "sketch", "plane": pose(),
              "loops": [[
                  {"kind": "line", "id": "bottom", "to": ["20", "0"]},
                  {"kind": "bezier", "id": "arch", "controls": ctrl, "to": ["0", "0"]},
              ]]}
        ext = {"id": "e", "op": "extrude", "profile": "profile",
               "distance": q(p["height"])}
        return recipe("bezier_arch", [sk, ext], "e", 4)
    if kind == "freeform_ellipse_loft":
        steps = []
        sections = []
        for i, sec in enumerate(p["sections"]):
            name = f"s{i}"
            a, b = sec["semi_a"], sec["semi_b"]
            sk = {"id": name, "op": "sketch", "plane": pose((0, 0, sec["z"])),
                  "loops": [[{"kind": "ellipse", "id": "e1", "centre": ["0", "0"],
                              "axis": [q(a), "0"], "ratio": q(b / a)}]]}
            steps.append(sk)
            sections.append({"profile": name, "start": ["e1"]})
        steps.append({"id": "l", "op": "loft", "sections": sections, "shape": "ruled"})
        return recipe("ellipse_loft", steps, "l", 4)
    if kind == "freeform_bezier_loft":
        s = p["scale"]; z = p["height"]; height = 10.0
        def arch_sketch(name, scale, zz):
            return {"id": name, "op": "sketch", "plane": pose((0, 0, zz)),
                    "loops": [[
                        {"kind": "line", "id": "bottom", "to": [q(20 * scale), "0"]},
                        {"kind": "bezier", "id": "arch",
                         "controls": [[q(20 * scale), q(10 * scale)],
                                      ["0", q(10 * scale)]],
                         "to": ["0", "0"]},
                    ]]}
        sections = [
            {"profile": "s0", "start": ["bottom"]},
            {"profile": "s1", "start": ["bottom"]},
        ]
        loft = {"id": "l", "op": "loft", "sections": sections, "shape": "ruled"}
        return recipe("bezier_loft", [arch_sketch("s0", 1.0, 0.0),
                                      arch_sketch("s1", s, z), loft], "l", 4)
    if kind == "twist":
        # 10 x 10 x 100 bar centred in x/y, z 0..100.
        b = block([10, 10, 100], "bar", (-5, -5, 0))
        tw = {"id": "twisted", "op": "twist", "body": "bar",
              "axis": {"point": ["0", "0", "0"], "direction": ["0", "0", "1"]},
              "angle": q(p["angle"]), "length": "100"}
        return recipe("twist", [b, tw], "twisted", 5)
    if kind == "bend":
        # Plate x -15..15, y 19..21, z 0..20, bent about z.
        b = block([30, 2, 20], "plate", (-15, 19, 0))
        be = {"id": "bent", "op": "bend", "body": "plate",
              "axis": {"point": ["0", "0", "0"], "direction": ["0", "0", "1"]},
              "toward": [q(v) for v in p["toward"]], "radius": q(p["radius"])}
        return recipe("bend", [b, be], "bent", 5)
    if kind in ("export_files", "weight"):
        solid = p["solid"]
        return recipe("solid", [primitive(solid, "b")], "b", 4)
    if kind in ("section", "drawing"):
        base = primitive(p["base"], "b")
        return recipe("view", [base], "b", 4)
    if kind == "open_file":
        return None
    raise ValueError(f"no Catallax recipe for {cid} ({kind})")


def resolve_path(value, root):
    if value.startswith("repo:"):
        return str(Path(root) / value[5:])
    if value.startswith("site-cache:"):
        return value[len("site-cache:"):]
    if value.startswith(("crates/", "tools/")):
        return str(Path(root) / value)
    return value


def parse_json_lines(text):
    out = []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        try:
            out.append(json.loads(line))
        except Exception:
            pass
    return out


def run_subprocess(cmd, timeout=180, input_text=None, env=None, prefix=None):
    started = time.perf_counter()
    if prefix:
        cmd = list(prefix) + list(cmd)
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout,
                              input=input_text, env=env)
    except subprocess.TimeoutExpired:
        return {"status": "timeout", "ms": timeout * 1000.0}
    wall_ms = (time.perf_counter() - started) * 1000.0
    if proc.returncode != 0:
        return {"status": "failed", "ms": wall_ms,
                "error": (proc.stderr or proc.stdout)[-1200:]}
    return {"status": "ok", "ms": wall_ms, "stdout": proc.stdout, "stderr": proc.stderr}


def run_verify_recipe(case, recipe_obj, outdir, tools, files_text=None, file_sha=None):
    out = Path(outdir) / "verify"
    out.mkdir(parents=True, exist_ok=True)
    problem = recipe_obj
    if files_text is not None:
        problem = {"format": "catallax-import-recipe/1", "recipe": recipe_obj,
                   "files": {file_sha: files_text}}
    request = {
        "format": "catallax-request/1",
        "source": "recipe",
        "problem": problem,
        "out": str(out),
        "max_work": 100000000,
    }
    res = run_subprocess([tools["catallax_verify"], "stream"], timeout=tools.get("timeout", 180),
                         input_text=json.dumps(request) + "\n", prefix=tools.get("prefix"))
    if res["status"] != "ok":
        return res
    lines = parse_json_lines(res["stdout"])
    if not lines:
        return {"status": "failed", "error": "catallax-verify printed no response"}
    response = lines[-1]
    manifest = response.get("manifest", {})
    status = manifest.get("status")
    step = out / "answer.step"
    record = {
        "status": "answered" if status == "answered" and step.exists() else "refused",
        "manifest_status": status,
        "manifest_format": manifest.get("format"),
        "exact": manifest.get("exact"),
        "refusal": manifest.get("refusal"),
        "verified_ms": response.get("wall_ms"),
        "verify_work": response.get("work"),
        "ms": res["ms"],
    }
    if step.exists():
        record["step"] = str(step)
    if status != "answered":
        record["error"] = json.dumps(manifest.get("refusal") or manifest)[:800]
    return record


def read_public_text(p):
    data = Path(p["file"]).read_bytes()
    sha = hashlib.sha256(data).hexdigest()
    if sha != p["sha256"]:
        raise ValueError(f"public file sha256 mismatch: {sha} != {p['sha256']}")
    return data.decode("utf-8"), sha


def run_public_catallax(case, outdir, tools):
    p = case["params"]
    op = p["op"]
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    timeout = tools.get("timeout", 180)
    if op == "open":
        target = out / "open"
        res = run_subprocess([tools["site_probe"], "open", p["file"], str(target)],
                             timeout=timeout, prefix=tools.get("prefix"))
        if res["status"] != "ok":
            return res
        lines = parse_json_lines(res["stdout"])
        if not lines:
            return {"status": "failed", "error": "site_probe open printed no JSON"}
        record = lines[-1]
        record["ms"] = res["ms"]
        record["status"] = "answered" if record.get("outcome") == "opened" else "refused"
        if "step" in record:
            record["step"] = str(target / record["step"])
        return record
    if op == "move_face":
        saves = out / "saved"
        saves.mkdir(parents=True, exist_ok=True)
        job = {"file": p["file"], "saves": str(saves),
               "steps": {"open": None,
                         "move": {"body": 0, "by": "1", "face": p["face_key"]}}}
        job_path = out / "job.json"
        job_path.write_text(json.dumps(job))
        res = run_subprocess([tools["guard_probe"], str(job_path)], timeout=timeout,
                             prefix=tools.get("prefix"))
        if res["status"] != "ok":
            return res
        answers = {item.get("step"): item.get("answer", {}) for item in parse_json_lines(res["stdout"])}
        answer = answers.get("move") or {}
        if answer.get("is") == "refused" or "volume" not in answer:
            return {"status": "refused", "ms": res["ms"],
                    "error": json.dumps(answer)[:800], "detail": answer}
        files = answer.get("files") or []
        record = {"status": "answered", "volume": answer.get("volume"),
                  "volume_error": answer.get("within"), "ms": res["ms"],
                  "guard_detail": {k: v for k, v in answer.items() if k != "files"}}
        if files:
            record["step"] = files[0]
        return record
    if op in ("section", "drawing"):
        recipe_obj = import_recipe(p)
        text, sha = read_public_text(p)
        request = {"recipe": recipe_obj, "files": {sha: text}}
        if op == "section":
            request["sections"] = [p["plane"]]
            request["views"] = []
        else:
            request["sections"] = []
            request["views"] = [{"direction": p["direction"]}]
        req = out / "views.json"
        req.write_text(json.dumps(request))
        res = run_subprocess([tools["site_probe"], "views", str(req), str(out)],
                             timeout=timeout, prefix=tools.get("prefix"))
        if res["status"] != "ok":
            return res
        lines = parse_json_lines(res["stdout"])
        if not lines:
            return {"status": "failed", "error": "site_probe views printed no JSON"}
        record = lines[-1]
        record["ms"] = res["ms"]
        if record.get("outcome") != "built":
            record["status"] = "refused"
            return record
        record["status"] = "answered"
        if op == "section":
            sections = record.get("sections", [])
            record["section_lengths"] = [s.get("length") for s in sections]
            refused = [s.get("refused") for s in sections if s.get("refused")]
            if refused:
                record["section_error"] = refused[0]
        else:
            view = (record.get("views") or [{}])[0]
            record["visible"] = view.get("visible")
            record["hidden"] = view.get("hidden")
            record["uncertain"] = view.get("uncertain")
            record["strokes"] = view.get("strokes") or []
        return record
    return run_public_build(case, outdir, tools)


def run_public_build(case, outdir, tools):
    """Build a public operation from the tolerant opened file, as the app does."""
    p = case["params"]
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    timeout = tools.get("timeout", 180)
    recipe_obj = build_recipe(case, tools["root"])
    text, sha = read_public_text(p)
    request = {
        "recipe": recipe_obj,
        "files": {sha: text},
        "measure": False,
        "step": True,
        "iges": False,
    }
    req = out / "build.json"
    req.write_text(json.dumps(request))
    res = run_subprocess([tools["site_probe"], "build", str(req), str(out)],
                         timeout=timeout, prefix=tools.get("prefix"))
    if res["status"] != "ok":
        return res
    lines = parse_json_lines(res["stdout"])
    if not lines:
        return {"status": "failed", "error": "site_probe build printed no JSON"}
    record = lines[-1]
    record["ms"] = res["ms"]
    if record.get("outcome") == "built" and record.get("step"):
        record["status"] = "answered"
        record["step"] = str(out / record["step"])
    else:
        record["status"] = "refused" if record.get("outcome") == "refused" else "failed"
    return record


def import_recipe(p):
    return recipe("import_" + p["model_id"], [import_step(p)], "part", 4)


def run_catallax(case, outdir, tools):
    root = tools["root"]
    cid = case["id"]
    kind = case["kind"]
    p = case["params"]
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    timeout = tools.get("timeout", 180)
    if kind == "public_op":
        return run_public_catallax(case, outdir, tools)
    if kind.startswith("hard_"):
        recipe_obj = build_recipe(case, root)
        return run_verify_recipe(case, recipe_obj, outdir, tools)
    if kind == "open_file":
        src = resolve_path(p["source"], root)
        target = out / "open"
        res = run_subprocess([tools["site_probe"], "open", src, str(target)], timeout=timeout, prefix=tools.get("prefix"))
        if res["status"] != "ok":
            return res
        lines = parse_json_lines(res["stdout"])
        if not lines:
            return {"status": "failed", "error": "site_probe open printed no JSON"}
        record = lines[-1]
        record["ms"] = res["ms"]
        if record.get("outcome") == "opened":
            record["status"] = "answered"
        else:
            record["status"] = "refused"
        if "step" in record:
            record["step"] = str(target / record["step"])
        return record
    if kind in ("loose_edit", "move_face"):
        src = resolve_path(p["file"], root)
        saves = out / "saved"
        saves.mkdir(parents=True, exist_ok=True)
        if kind == "loose_edit":
            if "guard_steps" in p:
                steps = {"open": None, "edit": p["guard_steps"]}
            elif p["op"] == "cylinder_cut":
                steps = {"open": None, "edit": [
                    {"id": "tool", "op": "cylinder", "radius": q(p["radius"]),
                     "height": q(p["height"]),
                     "pose": {"rotation": ["1", "0", "0", "0"],
                              "translation": [q(v) for v in p["base"]]}},
                    {"id": "cut", "op": "boolean", "kind": "subtract",
                     "target": "part", "tool": "tool"},
                ]}
            else:
                return {"status": "failed", "error": "unsupported loose edit"}
            job = {"file": src, "saves": str(saves), "steps": steps}
            step_name = "edit"
        else:
            job = {"file": src, "saves": str(saves),
                   "steps": {"open": None,
                             "move": {"body": 0, "by": q(p["by"]), "face": p["face_key"]}}}
            step_name = "move"
        job_path = out / "job.json"
        job_path.write_text(json.dumps(job))
        res = run_subprocess([tools["guard_probe"], str(job_path)], timeout=timeout, prefix=tools.get("prefix"))
        if res["status"] != "ok":
            return res
        answers = {item.get("step"): item.get("answer", {}) for item in parse_json_lines(res["stdout"])}
        answer = answers.get(step_name)
        if not answer:
            return {"status": "failed", "error": f"no {step_name} answer: {res['stdout'][-400:]}"}
        if answer.get("is") == "refused" or "volume" not in answer:
            return {"status": "refused", "ms": res["ms"],
                    "error": json.dumps(answer)[:800], "detail": answer}
        files = answer.get("files") or []
        record = {
            "status": "answered",
            "volume": answer.get("volume"),
            "volume_error": answer.get("within"),
            "ms": res["ms"],
            "guard_detail": {k: v for k, v in answer.items() if k != "files"},
        }
        if files:
            record["step"] = files[0]
        return record
    if kind == "weight":
        recipe_obj = build_recipe(case, root)
        req = out / "request.json"
        req.write_text(json.dumps({"recipe": recipe_obj}))
        res = run_subprocess([tools["site_probe"], "build", str(req), str(out)], timeout=timeout, prefix=tools.get("prefix"))
        if res["status"] != "ok":
            return res
        lines = parse_json_lines(res["stdout"])
        if not lines:
            return {"status": "failed", "error": "site_probe build printed no JSON"}
        record = lines[-1]
        record["ms"] = res["ms"]
        if record.get("outcome") == "built":
            record["status"] = "answered"
            record["volume"] = record.get("volume")
            record["volume_lo"] = record.get("volume_lo")
            record["volume_hi"] = record.get("volume_hi")
            record["error_bound"] = record.get("volume_error")
            if "step" in record:
                record["step"] = str(out / record["step"])
        else:
            record["status"] = "refused"
        return record
    if kind in ("section", "drawing"):
        recipe_obj = build_recipe(case, root)
        request = {"recipe": recipe_obj}
        if kind == "section":
            request["sections"] = p["planes"]
            request["views"] = []
        else:
            request["sections"] = []
            request["views"] = [{"direction": p["direction"]}]
        req = out / "views.json"
        req.write_text(json.dumps(request))
        res = run_subprocess([tools["site_probe"], "views", str(req), str(out)], timeout=timeout, prefix=tools.get("prefix"))
        if res["status"] != "ok":
            return res
        lines = parse_json_lines(res["stdout"])
        if not lines:
            return {"status": "failed", "error": "site_probe views printed no JSON"}
        record = lines[-1]
        record["ms"] = res["ms"]
        if record.get("outcome") != "built":
            record["status"] = "refused"
            return record
        record["status"] = "answered"
        if kind == "section":
            sections = record.get("sections", [])
            record["section_lengths"] = [s.get("length") for s in sections]
            refused = [s.get("refused") for s in sections if s.get("refused")]
            if refused:
                record["section_error"] = refused[0]
        else:
            view = (record.get("views") or [{}])[0]
            record["visible"] = view.get("visible")
            record["hidden"] = view.get("hidden")
            record["uncertain"] = view.get("uncertain")
            record["strokes"] = view.get("strokes") or []
        return record
    if kind == "export_files":
        recipe_obj = build_recipe(case, root)
        req = out / "request.json"
        req.write_text(json.dumps({"recipe": recipe_obj}))
        res = run_subprocess([tools["site_probe"], "build", str(req), str(out)], timeout=timeout, prefix=tools.get("prefix"))
        if res["status"] != "ok":
            return res
        lines = parse_json_lines(res["stdout"])
        if not lines:
            return {"status": "failed", "error": "site_probe build printed no JSON"}
        record = lines[-1]
        record["ms"] = res["ms"]
        if record.get("outcome") == "built":
            record["status"] = "answered"
            record["volume"] = record.get("volume")
            record["volume_error"] = record.get("volume_error")
            if "step" in record:
                record["step"] = str(out / record["step"])
            if "iges" in record:
                record["igs"] = str(out / record["iges"])
        else:
            record["status"] = "refused"
        return record
    # All remaining cases build a recipe and export STEP through the public
    # verification stream.
    recipe_obj = build_recipe(case, root)
    return run_verify_recipe(case, recipe_obj, outdir, tools)
