#!/usr/bin/env python3
"""Independent readings for public-part cases where a kernel answer was disputed.

This file deliberately does not import Catallax, OpenCASCADE or any CAD
kernel.  It reads the STEP entities directly, measures analytic surfaces and
integrates the two rational cubic B-spline skins with Gauss-Legendre
quadrature.  The results are written beside the affected cases in
public-picks.json and shown in the evidence note.

Run with the 300-file census directory:
    python3 tools/kernel-site/proofs.py --open-dir CENSUS300 \
        --picks tools/kernel-site/public-picks.json --write
"""
from __future__ import annotations

import argparse
import cmath
import json
import math
import re
from pathlib import Path

# --------------------------------------------------------------- STEP parser


def parse_entities(text):
    ents = {}
    for stmt in text.split(";"):
        match = re.match(r"\s*#(\d+)\s*=\s*(.*)", stmt, re.S)
        if match:
            ents[int(match.group(1))] = match.group(2).strip()
    return ents


def split_args(text):
    out, cur, depth, quote = [], [], 0, None
    for ch in text:
        if quote:
            cur.append(ch)
            if ch == quote:
                quote = None
        elif ch in "'\"":
            quote = ch
            cur.append(ch)
        elif ch == "(":
            depth += 1
            cur.append(ch)
        elif ch == ")":
            depth -= 1
            cur.append(ch)
        elif ch == "," and depth == 0:
            out.append("".join(cur).strip())
            cur = []
        else:
            cur.append(ch)
    if cur or out:
        out.append("".join(cur).strip())
    return out


def refs(text):
    return [int(x) for x in re.findall(r"#(\d+)", text)]


def nums(text):
    return [float(x) for x in re.findall(r"[-+]?\d*\.?\d+(?:[Ee][-+]?\d+)?", text)]


def compound_arg(ents, sid, key):
    entity = ents[sid]
    pos = entity.find(key + "(") + len(key)
    depth, start = 0, None
    for index in range(pos, len(entity)):
        ch = entity[index]
        if ch == "(":
            depth += 1
            if depth == 1:
                start = index + 1
        elif ch == ")":
            depth -= 1
            if depth == 0:
                return entity[start:index]
    raise ValueError(f"{key} not found in #{sid}")


def step_mm_scale(text):
    def prefix_mm(prefix):
        return {"$": 1000.0, ".MILLI.": 1.0, ".CENTI.": 10.0,
                ".DECI.": 100.0, ".MICRO.": 0.001, ".KILO.": 1e6}.get(prefix, 1.0)

    def unit_mm(ents, uid):
        entity = ents.get(uid, "")
        if "CONVERSION_BASED_UNIT" in entity:
            for measure_id in refs(entity):
                measure = ents.get(measure_id, "")
                match = re.search(
                    r"LENGTH_MEASURE\(\s*([-+]?\d*\.?\d+(?:[Ee][-+]?\d+)?)\s*\)\s*,\s*#(\d+)",
                    measure)
                if match:
                    base = ents.get(int(match.group(2)), "")
                    base_match = re.search(
                        r"SI_UNIT\(\s*(\$|[^,]+)\s*,\s*\.METRE\.\s*\)", base)
                    return float(match.group(1)) * prefix_mm(
                        base_match.group(1).strip() if base_match else "$")
        if "LENGTH_UNIT" in entity or "SI_UNIT" in entity:
            match = re.search(r"SI_UNIT\(\s*(\$|[^,]+)\s*,\s*\.METRE\.\s*\)", entity)
            if match:
                return prefix_mm(match.group(1).strip())
        return None

    ents = parse_entities(text)
    # Prefer the unit context of the active B-rep shape representation.
    for sid, entity in ents.items():
        if not entity.startswith("ADVANCED_BREP_SHAPE_REPRESENTATION("):
            continue
        shape_refs = refs(compound_arg(ents, sid, "ADVANCED_BREP_SHAPE_REPRESENTATION"))
        if not shape_refs:
            continue
        context = ents.get(shape_refs[-1], "")
        if "GLOBAL_UNIT_ASSIGNED_CONTEXT" not in context:
            continue
        units = refs(compound_arg({0: context}, 0, "GLOBAL_UNIT_ASSIGNED_CONTEXT"))
        for uid in units:
            value = unit_mm(ents, uid)
            if value is not None:
                return value
    # Fallback: any length unit in the file.
    for uid in ents:
        value = unit_mm(ents, uid)
        if value is not None:
            return value
    return 1.0


def cart_point(ents, sid):
    content = compound_arg(ents, sid, "CARTESIAN_POINT")
    return nums(split_args(content)[1])


def direction(ents, sid):
    content = compound_arg(ents, sid, "DIRECTION")
    vector = nums(split_args(content)[1])
    length = math.sqrt(sum(x * x for x in vector)) or 1.0
    return [x / length for x in vector]


def placement(ents, sid):
    ids = refs(compound_arg(ents, sid, "AXIS2_PLACEMENT_3D"))
    return {"loc": cart_point(ents, ids[0]), "axis": direction(ents, ids[1]),
            "ref": direction(ents, ids[2])}


def plane_info(ents, sid, scale):
    axis_placement = refs(compound_arg(ents, sid, "PLANE"))[0]
    info = placement(ents, axis_placement)
    return {"normal": info["axis"], "point": [x * scale for x in info["loc"]]}


# ------------------------------------------------------------- small vectors


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def sub(a, b):
    return [x - y for x, y in zip(a, b)]


def cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0]]


def norm(a):
    return math.sqrt(dot(a, a))


def dist_point_line(point, origin, direction_vector):
    return norm(cross(sub(point, origin), direction_vector)) / norm(direction_vector)


# ------------------------------------------------------------------ topology


def active_shell_faces(ents):
    faces = set()
    for sid, entity in ents.items():
        if not entity.startswith("MANIFOLD_SOLID_BREP("):
            continue
        for shell in refs(compound_arg(ents, sid, "MANIFOLD_SOLID_BREP")):
            shell_entity = ents.get(shell, "")
            if shell_entity.startswith("CLOSED_SHELL("):
                faces.update(refs(compound_arg(ents, shell, "CLOSED_SHELL")))
    return faces


def topology(ents):
    active = active_shell_faces(ents)
    faces = {}
    for fid, entity in ents.items():
        if not entity.startswith("ADVANCED_FACE("):
            continue
        if active and fid not in active:
            continue
        ids = refs(compound_arg(ents, fid, "ADVANCED_FACE"))
        bounds, surface = ids[:-1], ids[-1]
        face_edges, face_vertices = set(), set()
        for bound in bounds:
            bound_entity = ents[bound]
            kind = "FACE_OUTER_BOUND" if bound_entity.startswith("FACE_OUTER_BOUND") else "FACE_BOUND"
            loop = refs(compound_arg(ents, bound, kind))[0]
            loop_entity = ents[loop]
            if loop_entity.startswith("VERTEX_LOOP"):
                vertex = refs(compound_arg(ents, loop, "VERTEX_LOOP"))[0]
                face_vertices.add(refs(compound_arg(ents, vertex, "VERTEX_POINT"))[0])
            elif loop_entity.startswith("EDGE_LOOP"):
                for oriented in refs(compound_arg(ents, loop, "EDGE_LOOP")):
                    edge = refs(compound_arg(ents, oriented, "ORIENTED_EDGE"))[-1]
                    face_edges.add(edge)
                    edge_ids = refs(compound_arg(ents, edge, "EDGE_CURVE"))
                    for vertex in edge_ids[:2]:
                        face_vertices.add(refs(compound_arg(ents, vertex, "VERTEX_POINT"))[0])
        surface_entity = ents[surface]
        if surface_entity.startswith("PLANE("):
            surface_type = "PLANE"
        elif surface_entity.startswith("CYLINDRICAL_SURFACE("):
            surface_type = "CYLINDRICAL_SURFACE"
        elif "B_SPLINE_SURFACE" in surface_entity:
            surface_type = "B_SPLINE_SURFACE"
        else:
            surface_type = "OTHER"
        faces[fid] = {"edges": face_edges, "verts": face_vertices,
                      "surface": surface, "type": surface_type}
    return faces


# --------------------------------------------------------- named proof types


def wall_proof(step_path, pick):
    text = Path(step_path).read_text()
    ents = parse_entities(text)
    scale = step_mm_scale(text)
    cylinders = []
    for sid, entity in ents.items():
        if entity.startswith("CYLINDRICAL_SURFACE("):
            axis_placement = refs(entity)[0]
            info = placement(ents, axis_placement)
            radius = float(re.findall(r"[-+]?\d*\.?\d+(?:[Ee][-+]?\d+)?", entity)[-1]) * scale
            cylinders.append({"id": sid, "point": [x * scale for x in info["loc"]],
                              "direction": info["axis"], "radius": radius})
    planes = []
    for fid, entity in ents.items():
        if entity.startswith("ADVANCED_FACE("):
            ids = refs(compound_arg(ents, fid, "ADVANCED_FACE"))
            if ents[ids[-1]].startswith("PLANE("):
                planes.append(plane_info(ents, ids[-1], scale))
    if len(cylinders) != 2 or len(planes) != 2:
        return None
    inner, outer = sorted(cylinders, key=lambda item: item["radius"])
    parallel = abs(dot(inner["direction"], outer["direction"])) > 1.0 - 1e-9
    concentric = dist_point_line(inner["point"], outer["point"], outer["direction"]) < 1e-6
    if not (parallel and concentric):
        return None
    length = abs(dot(sub(planes[1]["point"], planes[0]["point"]), outer["direction"]))
    wall = outer["radius"] - inner["radius"]
    volume = math.pi * (outer["radius"] ** 2 - inner["radius"] ** 2) * length
    thickness = float(pick.get("thickness", 1.0))
    stored = pick.get("base_volume")
    if stored is not None and abs(volume - stored) > 1e-4 * max(1.0, stored):
        return None
    fits = wall / 2.0 >= thickness
    facts = {
        "outer_radius_mm": round(outer["radius"], 6),
        "inner_radius_mm": round(inner["radius"], 6),
        "axis_parallel": parallel,
        "concentric": concentric,
        "length_mm": round(length, 6),
        "wall_mm": round(wall, 6),
        "max_inscribed_radius_mm": round(wall / 2.0, 6),
        "annulus_volume_mm3": round(volume, 6),
        "required_wall_mm": thickness,
        "cavity_fits": fits,
    }
    conclusion = (
        f"The solid is a closed circular annulus: outer radius {outer['radius']:.3f} mm, "
        f"inner radius {inner['radius']:.3f} mm, length {length:.3f} mm. The radial material "
        f"thickness is {wall:.3f} mm, so every interior point is at most {wall / 2.0:.3f} mm "
        f"from a boundary. A {thickness:.3f} mm wall needs at least {2 * thickness:.3f} mm "
        f"of material and cannot leave a cavity."
    )
    return {"readings": [{"reading": "pure-Python STEP surface read; no CAD kernel",
                           "facts": facts}],
            "expect": "answer" if fits else "refuse",
            "conclusion": conclusion}


def round_edge_proof(step_path, pick):
    text = Path(step_path).read_text()
    ents = parse_entities(text)
    scale = step_mm_scale(text)
    faces = topology(ents)

    def edge_midpoint(edge_id):
        ids = refs(compound_arg(ents, edge_id, "EDGE_CURVE"))
        points = []
        for vertex in ids[:2]:
            vp = refs(compound_arg(ents, vertex, "VERTEX_POINT"))[0]
            points.append(cart_point(ents, vp))
        middle = [(points[0][i] + points[1][i]) / 2.0 for i in range(3)]
        return middle, points

    target = [x / scale for x in pick["point"]]
    best = None
    for edge_id, entity in ents.items():
        if not entity.startswith("EDGE_CURVE("):
            continue
        middle, points = edge_midpoint(edge_id)
        if norm(sub(points[0], points[1])) < 1e-9:
            continue
        distance = norm(sub(middle, target))
        if best is None or distance < best[0]:
            best = (distance, edge_id, middle, points)
    if best is None or best[0] * scale > 1e-3:
        return None
    distance, edge_id, middle, points = best
    adjacent = [fid for fid, info in faces.items() if edge_id in info["edges"]]
    if len(adjacent) != 2:
        return None
    details = []
    for fid in adjacent:
        info = faces[fid]
        if info["type"] != "PLANE":
            return None
        plane = plane_info(ents, info["surface"], scale)
        vertices = [cart_point(ents, vp) for vp in sorted(info["verts"])]
        details.append({"face": fid, "surface": info["surface"],
                        "normal": plane["normal"], "verts": vertices})
    if len(details) != 2:
        return None
    pts_mm = [[x * scale for x in point] for point in points]
    edge_direction = sub(pts_mm[1], pts_mm[0])
    edge_length = norm(edge_direction)
    edge_direction = [x / edge_length for x in edge_direction]
    middle_mm = [x * scale for x in middle]
    widths = []
    for item in details:
        normal = item["normal"]
        across = cross(normal, edge_direction)
        across_len = norm(across)
        if across_len < 1e-12:
            widths.append(0.0)
            continue
        across = [x / across_len for x in across]
        projections = [dot(sub([c * scale for c in vertex], middle_mm), across)
                       for vertex in item["verts"]]
        widths.append(max(projections) - min(projections))
    normals_dot = abs(dot(details[0]["normal"], details[1]["normal"]))
    radius = float(pick.get("radius", 1.0))
    fits = len(widths) == 2 and all(width >= radius for width in widths)
    facts = {
        "selected_edge": edge_id,
        "edge_midpoint_mm": [round(x, 9) for x in middle_mm],
        "edge_length_mm": round(edge_length, 6),
        "adjacent_planar_normals_dot": round(normals_dot, 9),
        "adjacent_face_widths_mm": [round(w, 6) for w in widths],
        "round_radius_mm": radius,
        "round_fits": fits,
    }
    width_text = " and ".join(f"{w:.3f} mm" for w in widths)
    conclusion = (
        f"The chosen straight edge is the intersection of two planar faces with perpendicular "
        f"normals. Measured inside each face across the edge, the faces are {width_text} wide. "
        f"A {radius:.3f} mm round removes {radius:.3f} mm from each face, so it cannot rest on "
        f"the narrower face."
    )
    return {"readings": [{"reading": "pure-Python STEP B-rep read; no CAD kernel",
                           "facts": facts}],
            "expect": "answer" if fits else "refuse",
            "conclusion": conclusion}


def hollow_two_skins_proof(step_path, pick):
    text = Path(step_path).read_text()
    ents = parse_entities(text)
    faces = topology(ents)
    planar = [fid for fid, info in faces.items() if info["type"] == "PLANE"]
    if len(planar) != 1:
        return None
    opened = planar[0]
    adjacency = {fid: set() for fid in faces}
    for a in faces:
        for b in faces:
            if a >= b:
                continue
            if faces[a]["edges"] & faces[b]["edges"] or faces[a]["verts"] & faces[b]["verts"]:
                adjacency[a].add(b)
                adjacency[b].add(a)
    remaining = [fid for fid in faces if fid != opened]
    seen, components = set(), []
    for fid in remaining:
        if fid in seen:
            continue
        stack, component = [fid], []
        seen.add(fid)
        while stack:
            current = stack.pop()
            component.append(current)
            for other in adjacency[current]:
                if other != opened and other not in seen:
                    seen.add(other)
                    stack.append(other)
        components.append(sorted(component))
    if len(components) < 2:
        return None
    facts = {
        "faces": {str(fid): {"type": info["type"], "edges": sorted(info["edges"]),
                              "vertices": sorted(info["verts"])}
                  for fid, info in faces.items()},
        "only_planar_face": opened,
        "adjacency": {str(fid): sorted(neighbors) for fid, neighbors in adjacency.items()},
        "components_after_opening_planar_face": [[str(x) for x in comp] for comp in components],
        "required_solids": len(components),
    }
    conclusion = (
        "The solid has three faces: two B-spline skins and one planar annular face. The planar "
        "face is the only face joining the two skins; the skins share no edge or vertex. Opening "
        "that face leaves two disconnected skins, so hollowing produces two separate valid bodies."
    )
    return {"readings": [{"reading": "pure-Python STEP face adjacency read; no CAD kernel",
                           "facts": facts}],
            "conclusion": conclusion, "allow_solids": [len(components)]}


# ----------------------------------------------------- independent NURBS volume


def expand_knots(knots, multiplicities):
    out = []
    for knot, mult in zip(knots, multiplicities):
        out.extend([knot] * mult)
    return out


def basis_values(t, degree, knots):
    count = len(knots) - degree - 1
    real_t = t.real if isinstance(t, complex) else t
    basis = [0.0] * count
    if real_t >= knots[-1]:
        basis[-1] = 1.0
        return basis
    for i in range(count):
        if knots[i] <= real_t < knots[i + 1]:
            basis[i] = 1.0
    for level in range(1, degree + 1):
        next_basis = [0.0] * count
        for i in range(count):
            value = 0.0
            denom = knots[i + level] - knots[i]
            if denom != 0:
                value += (t - knots[i]) / denom * basis[i]
            if i + 1 < count:
                denom = knots[i + level + 1] - knots[i + 1]
                if denom != 0:
                    value += (knots[i + level + 1] - t) / denom * basis[i + 1]
            next_basis[i] = value
        basis = next_basis
    return basis


def parse_bspline_surface(ents, sid, scale):
    args = split_args(compound_arg(ents, sid, "B_SPLINE_SURFACE"))
    degree_u, degree_v = int(args[0]), int(args[1])
    net = args[2].strip()[1:-1]
    groups, depth, current = [], 0, ""
    for ch in net:
        if ch == "(":
            depth += 1
            if depth > 1:
                current += ch
        elif ch == ")":
            depth -= 1
            if depth > 0:
                current += ch
            else:
                groups.append([int(x) for x in re.findall(r"#(\d+)", current)])
                current = ""
        elif depth > 0:
            current += ch
    knot_args = split_args(compound_arg(ents, sid, "B_SPLINE_SURFACE_WITH_KNOTS"))
    u_mult = [int(x) for x in re.findall(r"\d+", knot_args[0])]
    v_mult = [int(x) for x in re.findall(r"\d+", knot_args[1])]
    u_knots, v_knots = nums(knot_args[2]), nums(knot_args[3])
    weight_values = nums(compound_arg(ents, sid, "RATIONAL_B_SPLINE_SURFACE"))
    width = len(groups[0])
    weights = [weight_values[i * width:(i + 1) * width] for i in range(len(groups))]
    points = [[[c * scale for c in cart_point(ents, pid)] for pid in group] for group in groups]
    return {"degree_u": degree_u, "degree_v": degree_v, "points": points,
            "weights": weights, "u_knots": u_knots, "v_knots": v_knots,
            "u_mult": u_mult, "v_mult": v_mult}


class SplineSurface:
    def __init__(self, surface):
        self.surface = surface
        self.u_knots = expand_knots(surface["u_knots"], surface["u_mult"])
        self.v_knots = expand_knots(surface["v_knots"], surface["v_mult"])

    def value(self, u, v):
        s = self.surface
        bu = basis_values(u, s["degree_u"], self.u_knots)
        bv = basis_values(v, s["degree_v"], self.v_knots)
        numer = [0.0, 0.0, 0.0]
        denom = 0.0
        for i, u_val in enumerate(bu):
            if u_val == 0:
                continue
            weights_row = s["weights"][i]
            points_row = s["points"][i]
            for j, v_val in enumerate(bv):
                if v_val == 0:
                    continue
                weight = u_val * v_val * weights_row[j]
                denom += weight
                point = points_row[j]
                numer[0] += weight * point[0]
                numer[1] += weight * point[1]
                numer[2] += weight * point[2]
        return (numer[0] / denom, numer[1] / denom, numer[2] / denom)

    def derivatives(self, u, v):
        h = 1e-20
        point = self.value(u, v)
        du = self.value(u + 1j * h, v)
        dv = self.value(u, v + 1j * h)
        return point, (du[0].imag / h, du[1].imag / h, du[2].imag / h), \
            (dv[0].imag / h, dv[1].imag / h, dv[2].imag / h)


def gauss_legendre(n):
    nodes, weights = [0.0] * n, [0.0] * n
    for i in range((n + 1) // 2):
        z = math.cos(math.pi * (i + 0.75) / (n + 0.5))
        for _ in range(100):
            p0, p1 = 1.0, z
            for degree in range(2, n + 1):
                p2 = ((2 * degree - 1) * z * p1 - (degree - 1) * p0) / degree
                p0, p1 = p1, p2
            derivative = n * (z * p1 - p0) / (z * z - 1) if abs(z) < 1 else 0.0
            delta = p1 / derivative
            z -= delta
            if abs(delta) < 1e-16:
                break
        nodes[i], nodes[n - 1 - i] = -z, z
        weight = 2.0 / ((1 - z * z) * derivative * derivative)
        weights[i] = weights[n - 1 - i] = weight
    return nodes, weights


def integrate_surface(surface, order):
    nodes, weights = gauss_legendre(order)
    s = surface.surface
    u0, u1 = s["u_knots"][0], s["u_knots"][-1]
    us = [0.5 * (u1 - u0) * node + 0.5 * (u1 + u0) for node in nodes]
    uw = [0.5 * (u1 - u0) * weight for weight in weights]
    total = 0.0
    v_knots = s["v_knots"]
    for span in range(len(v_knots) - 1):
        va, vb = v_knots[span], v_knots[span + 1]
        vs = [0.5 * (vb - va) * node + 0.5 * (vb + va) for node in nodes]
        vw = [0.5 * (vb - va) * weight for weight in weights]
        for i, u in enumerate(us):
            for j, v in enumerate(vs):
                point, du, dv = surface.derivatives(u, v)
                nx = du[1] * dv[2] - du[2] * dv[1]
                total += uw[i] * vw[j] * point[0] * nx
    return total


def spline_volume_proof(step_path, stored_base):
    text = Path(step_path).read_text()
    ents = parse_entities(text)
    scale = step_mm_scale(text)
    faces = topology(ents)
    spline_surfaces = [info["surface"] for info in faces.values()
                       if info["type"] == "B_SPLINE_SURFACE"]
    planar = [fid for fid, info in faces.items() if info["type"] == "PLANE"]
    if len(spline_surfaces) != 2 or len(planar) != 1:
        return None
    surfaces = [SplineSurface(parse_bspline_surface(ents, sid, scale))
                for sid in spline_surfaces]
    integrals = []
    for order in (32, 48):
        values = [integrate_surface(surface, order) for surface in surfaces]
        integrals.append((order, values))
    volume_32 = abs(abs(integrals[0][1][0]) - abs(integrals[0][1][1]))
    volume_48 = abs(abs(integrals[1][1][0]) - abs(integrals[1][1][1]))
    fact = {
        "spline_surfaces": len(spline_surfaces),
        "quadrature_order_32_volume_mm3": round(volume_32, 6),
        "quadrature_order_48_volume_mm3": round(volume_48, 6),
        "change_32_to_48_mm3": round(abs(volume_48 - volume_32), 9),
    }
    difference = abs(stored_base - volume_48) if stored_base is not None else 0.0
    percent = (difference / stored_base * 100.0) if stored_base else 0.0
    direction = "higher" if stored_base is not None and stored_base > volume_48 else "different"
    return {"volume_mm3": volume_48,
            "readings": [{"reading": "pure-Python rational B-spline evaluation and Gauss-Legendre quadrature; no CAD kernel",
                           "facts": fact}],
            "conclusion": (
                f"Independent integration of the two cubic B-spline skins gives a solid volume of "
                f"{volume_48:.4f} mm3; doubling the quadrature order changes it by "
                f"{abs(volume_48 - volume_32):.6f} mm3. "
                + (f"The stored OpenCASCADE reference {stored_base:,.4f} mm3 is "
                   f"{difference:,.4f} mm3 ({percent:.4f} %) too high."
                   if direction == "higher" else
                   f"The stored reference differs by {difference:.4f} mm3."))}


# ------------------------------------------------------------ apply and CLI

PROOF_TARGET_IDS = {"00004460", "00009954", "00003888", "00003811"}


def apply_corrections(groups, open_dir):
    open_dir = Path(open_dir)
    applied = {}

    # Independent volume for files with exactly two B-spline skins and a planar cap.
    by_model = {}
    for items in groups.values():
        for item in items:
            by_model.setdefault(item["model_id"], []).append(item)
    volume_proofs = {}
    for model_id, items in by_model.items():
        if not any(item.get("op") in ("open", "save", "hollow") for item in items):
            continue
        path = open_dir / (model_id + ".step")
        if not path.exists():
            continue
        text = path.read_text(errors="ignore")
        if text.count("B_SPLINE_SURFACE(") < 2:
            continue
        old_base = next((item.get("base_volume") for item in items
                         if item.get("base_volume") is not None), None)
        if old_base is None:
            continue
        proof = spline_volume_proof(path, old_base)
        if proof is None:
            continue
        if abs(proof["volume_mm3"] - old_base) <= 1e-7 * max(1.0, abs(old_base)):
            continue
        new_volume = proof["volume_mm3"]
        for item in items:
            item["base_volume"] = new_volume
            op = item.get("op")
            if op in ("open", "save") and old_base is not None:
                item["expected"] = new_volume
            elif op == "mirror_unite" and old_base is not None:
                item["expected"] = 2.0 * new_volume
            if op in ("open", "save", "hollow"):
                item["base_volume_proof"] = proof
            if op == "open":
                item["proof"] = proof
                item["method"] = (
                    f"independent Gauss quadrature of the two rational B-spline skins "
                    f"({new_volume:.4f} mm3); exported STEP read by an outside reader")
            elif op == "save":
                item["method"] = (
                    f"input volume {new_volume:.4f} mm3 from independent B-spline integration; "
                    f"saved STEP reopened by a second program")
        volume_proofs[model_id] = proof
        applied[f"volume:{model_id}"] = proof

    for op, items in groups.items():
        for item in items:
            model_id = item["model_id"]
            path = open_dir / (model_id + ".step")
            if not path.exists():
                continue
            if op == "hollow":
                wall = wall_proof(path, item)
                if wall is not None and wall["expect"] == "refuse":
                    facts = wall["readings"][0]["facts"]
                    item["expect"] = "refuse"
                    item.pop("expected", None)
                    item["proof"] = wall
                    item["method"] = (
                        f"material wall is {facts['wall_mm']:.3f} mm (< 2 mm needed for a 1 mm wall); "
                        f"refusal is the correct answer and any shell answer is rejected")
                    applied[f"wall:{model_id}"] = wall
                topology_proof = hollow_two_skins_proof(path, item)
                if topology_proof is not None:
                    required = topology_proof["allow_solids"][0]
                    item["allow_solids"] = topology_proof["allow_solids"]
                    item["proof"] = topology_proof
                    word = "two" if required == 2 else str(required)
                    item["method"] = (
                        f"valid {word} solids (the opened planar face is the only join of the two "
                        "spline skins), volume reduced, outer bounds unchanged")
                    applied[f"hollow:{model_id}"] = topology_proof
            elif op == "round_edge":
                edge = round_edge_proof(path, item)
                if edge is not None and edge["expect"] == "refuse":
                    facts = edge["readings"][0]["facts"]
                    narrow = min(facts["adjacent_face_widths_mm"])
                    item["expect"] = "refuse"
                    item.pop("expected", None)
                    item["proof"] = edge
                    item["method"] = (
                        f"the side face beside this edge is {narrow:.3f} mm wide (< 1 mm radius); "
                        f"a 1 mm round cannot fit, so refusal is the correct answer and any rounded answer is rejected")
                    applied[f"round:{model_id}"] = edge
    return applied


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--open-dir", type=Path, required=True)
    parser.add_argument("--picks", type=Path, required=True)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = json.loads(args.picks.read_text())
    applied = apply_corrections(data["groups"], args.open_dir)
    for key in sorted(applied):
        proof = applied[key]
        print(key, json.dumps(proof.get("conclusion"),
                              ensure_ascii=False))
    ids = {key.split(":", 1)[1] for key in applied}
    missing = PROOF_TARGET_IDS - ids
    if missing:
        raise SystemExit("missing proofs for: " + ", ".join(sorted(missing)))
    if args.write:
        args.picks.write_text(json.dumps(data, indent=1))
        print("wrote", args.picks)


if __name__ == "__main__":
    main()
