#!/usr/bin/env python3
"""Write the P2 case lists for phase 6 steps 6.3, 6.2 and 6.9.

See tools/kernel-cases/README.md for usage and classification rules.
"""
import argparse
import gzip
import hashlib
import json
import math
import pathlib
import re
import subprocess
import sys
import tempfile

SOLIDCRAFT_URL = "https://github.com/tangency-labs/solidcraft.git"
# A full SHA: a short prefix could later match a crafted commit.
SOLIDCRAFT_COMMIT = "fa961941203541412a870b17e5c72b2e594794ad"
AGREED_LISTS_SHA256 = "fdb0fbee069aeb4dbc7c9e3073cc9db3ced579d5e889d9060368511d31624371"
CASES = "solidcore/crates/solidcore/tests/kernel_cases"
EXTENT = "crates/engine/src/extent_tests.rs"
COUNTS = {"fillets": 370, "shell": 72, "extent": 100}
ROOT = pathlib.Path(__file__).resolve().parents[2]
HERE = pathlib.Path(__file__).resolve().parent
OUT_JSON = ROOT / "docs/evidence/p2-case-lists.json"
OUT_MD = ROOT / "docs/evidence/p2-case-lists.md"

TIERS = ("proposed", "after-derivation", "not-proposed")

REASONS = {
    "corner": "Distinct selected edges meet without a proven smooth continuation. The junction needs checking under RECIPE 4.5.1 or 4.6.",
    "chamfer-curved": "A curved contact lacks a proven match between the donor setback and the distance from the edge in RECIPE 4.6.",
    "chamfer-end-trim": "A circular chamfer meets a tangent or oblique boundary. Its end trimming needs a Catallax derivation.",
    "chamfer-overflow": "A requested setback runs past the face trim. The result depends on whether the contact can continue under RECIPE 4.6.",
    "chamfer-angle": "A distance-angle chamfer. The recipe takes two distances, so the angle has to become a second distance first.",
    "refused": "SolidCraft expects or permits a refusal.",
    "smooth-edge": "The plane and cylinder meet tangentially along the entire edge. RECIPE 4.5 defines no blend there.",
    "no-closed-form": "The case supplies no closed-form volume to carry over.",
    "numerical-volume": "The donor volume comes from numerical evaluation and needs a Catallax value and error bound.",
    "equivalence-unverified": "Equivalence of the input geometry and operation to Catallax's recipe still needs to be established.",
    "missing-trace": "The case describes a kernel operation, but its blend call was not traced.",
    "missing-contacts": "The saved operands do not establish all the selected edges' contact faces.",
    "event-radius": "For a single straight convex plane/plane run with square end walls, the B-rep can stop at a proven convex boundary event and report the consumed face (RECIPE 4.5.1).",
    "circular-rim-overflow": "The round on a circular rim runs past the wall. The straight-run event construction does not give its volume.",
    "wall-overflow": "The donor clips the wall round after its rail passes the inner face. Catallax still needs a derivation of the overflow and the end trim where the wall meets the base.",
    "oblique-end-overflow": "The round runs past the basin rim and has oblique end walls. Its end regions need their own derivation.",
    "meeting-rails": "The two traced R7.5 rounds meet midway across the 15 mm face. Their joint result needs a derivation for both runs.",
    "tangent-end": "The run ends where it meets a face or a round tangentially. Catallax takes one-sided limits there (RECIPE 4.5.1), so the end needs its own derivation.",
    "cliff": "The run reaches an earlier round narrower than its ball, where Catallax's cliff rule applies (RECIPE 4.5.1).",
    "continuation": "A chamfer contact leaves its face. RECIPE 4.6 traces the contact onto a neighbouring face of the body at that step.",
    "overlap": "Regions from the same blend call overlap. Catallax's order-free set rule (RECIPE 4.5.1) decides which material stays.",
    "concave-kept": "A kept face has a concave edge or vertex. Catallax's distance shell puts an inner round of radius t there (RECIPE 4.7). SolidCraft's mitred shell is thicker there.",
    "open-rim": "A kept face meets an open face at more than 90 degrees inside the material, so the nearest kept point leaves the face. Catallax's cavity then has a pipe of radius t about that boundary edge (RECIPE 4.7).",
    "spline-wall": "A spline wall. The value waits on P9's certified offsets.",
    "rim-unverified": "The donor volume uses a nominal circular rim. The Catallax trim and its normal-sweep volume still need to be established under RECIPE 4.9.",
    "sharp-sheet": "The thickened sheet has sharp seams. Catallax fills them with projection sectors (RECIPE 4.9).",
}

# Where a case goes when it is not proposed for this list.
ELSEWHERE = {
    "6.13-curvature": "Curvature-continuous blends (RECIPE 4.5.3), step 6.13.",
    "6.13-variable": "Variable-radius fillets (RECIPE 4.5.2), step 6.13.",
    "6.7": "Offset, replace, move or delete a face: a direct edit, step 6.7.",
    "no-shell": "No shell, offset or thicken call: a later Boolean on an earlier shelled body.",
    "SolidDraft": "Application behaviour (picks, saving, undo, construction geometry, design versions). It belongs to SolidDraft's half of P2.",
}


def git(*args, cwd=None):
    return subprocess.run(["git", *args], cwd=cwd, check=True, capture_output=True, text=True).stdout.strip()


def fetch(dest):
    """Check out the files the lists read, at the pinned commit; data only,
    nothing in the checkout runs."""
    dest.mkdir(parents=True)
    git("init", "--quiet", cwd=dest)
    git("remote", "add", "origin", SOLIDCRAFT_URL, cwd=dest)
    git("sparse-checkout", "set", "--no-cone",
        f"/{CASES}/fillets/*.json", f"/{CASES}/fillets/*.bodies.json.gz",
        f"/{CASES}/shell/*.json", f"/{EXTENT}", cwd=dest)
    git("fetch", "--quiet", "--depth=1", "--filter=blob:none", "--no-tags", "origin", SOLIDCRAFT_COMMIT, cwd=dest)
    git("-c", "advice.detachedHead=false", "checkout", "--quiet", "--detach", SOLIDCRAFT_COMMIT, cwd=dest)


def case_files(src, area):
    folder = src / CASES / area
    return sorted(p for p in folder.glob("*.json") if not p.name.endswith(".bodies.json"))


PI = math.pi
ROUND_SECTION = 1 - PI / 4
ROUND_MOMENT = 5 / 6 - PI / 4


def wedge_volumes():
    targets = {}
    for degrees in range(30, 151, 15):
        angle = math.radians(degrees)
        width = math.sin(angle)
        prefix = f"cov-junction-wedge-{degrees:03d}"
        targets[f"{prefix}-chamfer"] = 198 * width * 30
        targets[f"{prefix}-round"] = (200 * width - 4 * (1 / math.tan(angle / 2) - (PI - angle) / 2)) * 30
    return targets


def rounded_shell_box_volume():
    root_two = math.sqrt(2)
    center = 1 + 4 * root_two

    def integrate_profile(floor, setback, radius):
        reach = radius / root_two
        start = 5 + floor - setback
        end = 6 + reach
        chamfer = (center - reach - floor) * (
            900 + 60 * (start + end) + PI * (start**2 + start * end + end**2) / 3
        )
        round_band = (
            (1620 + PI * (36 + radius**2)) * reach
            + (120 + 12 * PI) * (reach**2 + radius**2 * PI / 4) / 2
            - PI * reach**3 / 3
        )
        wall = (30 - center) * (900 + 120 * (6 + radius) + PI * (6 + radius)**2)
        return chamfer + round_band + wall

    return integrate_profile(0, 0, 4) - integrate_profile(2, 2 * root_two, 2)


def small_rounded_shell_volume():
    length, width, height, radius, wall = 0.0048, 0.003, 0.0022, 0.0006, 0.00018
    outer = (length * width - 4 * radius**2 * ROUND_SECTION) * height
    inner = ((length - 2 * wall) * (width - 2 * wall) - 4 * (radius - wall)**2 * ROUND_SECTION) * (height - wall)
    return outer - inner


VOLUME_TARGETS = {
    "1080-chamfer-beside-openings-fits": 4000 - 20 * 4**2 / 2,
    "1191-fillet-both-rims-of-a-tube-top": PI * (18.5**2 - 11.5**2) * 33 - 2 * PI * 30 * 4 * ROUND_SECTION,
    "12342-round-wall-and-ledge-edges-r2-5": 9520 - 52 * 2.5**2 * ROUND_SECTION,
    "16019-chamfer-1-on-the-top-rim-of-a-cylinder-r125": PI * 125**2 * 12 - PI * (125 - 1 / 3),
    "16019-fillet-1-on-the-top-rim-of-a-cylinder-r50": PI * 50**2 * 12 - 2 * PI * (50 * ROUND_SECTION - ROUND_MOMENT),
    "190-fillet-rim-as-tall-as-wall": PI * 13**2 * 2 - 2 * PI * (13 * 4 * ROUND_SECTION - 8 * ROUND_MOMENT),
    "1986-chamfer-arc-edge-of-joined-sectors": PI / 3 * ((100 - 36) * 20 + (36 - 9) * 18) - 27 * PI,
    "24294-round-corners-of-closed-over-pocket": 40 * 40 * 21 - 16 * 12 * 10 + 4 * 10 * 2**2 * ROUND_SECTION,
    "2752-fillet-rim-of-flat-cut-on-sphere": 9 * PI - 2 * PI * ROUND_SECTION,
    "2797-chamfer-two-distances-circular-rim": 50 * PI / 3,
    "2811-fillet-rib-roots": 29692.8 + 32 * 9 * 1.5**2 * ROUND_SECTION,
    "2852-fillet-outer-round-concentric-with-inner": 245 * 218 * 236 - 239 * 218 * 233 + 2 * 218 * (15**2 - 18**2) * ROUND_SECTION,
    "2893-chamfer-two-distances-across-the-whole-top-is-a-cone": 1800 * PI,
    "3276-chamfer-edge-of-1mm-protrusion-on-joined-l": 12200 - 20 * 0.5**2 / 2,
    "3868-chamfer-concave-edge-adds-material": 20**3 - 16**2 * 18 + (16 - 20) / 2,
    "5236-fillet-cylinder-end-with-its-own-radius": PI * 10**2 * 20 + 2 * PI * 10**3 / 3,
    "5300-fillet-tube-rim-as-wide-as-its-wall": PI * (10**2 - 9**2) * 20 - 2 * PI * (9 * ROUND_SECTION + 1 / 6),
    "814-chamfer-hex-hole-corners": 10 * (PI * 27.5**2 - 3 * math.sqrt(3) / 2 * 25**2 + 6 * math.sqrt(3)),
    "cov-fillet-section-chamfer-box-edge-3": 24000 - 40 * 3**2 / 2,
    "cov-fillet-section-round-box-edge-r3": 24000 - 40 * 3**2 * ROUND_SECTION,
    **wedge_volumes(),
    "every-boss-root-round-r10-as-tall-as-boss": 24000 + 640 * PI + 2 * PI * (8 * 10**2 * ROUND_SECTION + 10**3 * ROUND_MOMENT),
    "every-boss-root-round-r2": 24000 + 640 * PI + 2 * PI * (8 * 2**2 * ROUND_SECTION + 2**3 * ROUND_MOMENT),
    "every-boss-top-rim-r2": 24000 + 640 * PI - 2 * PI * (8 * 2**2 * ROUND_SECTION - 2**3 * ROUND_MOMENT),
    "every-chamfer-box-edge-2": 24000 - 40 * 2**2 / 2,
    "every-chamfer-box-edge-two-distances-3-1-flipped": 24000 - 40 * 3 / 2,
    "every-chamfer-box-edge-two-distances-3-1": 24000 - 40 * 3 / 2,
    "every-hole-both-rims-chamfer-1": 16000 - 250 * PI - 2 * PI * (5 + 1 / 3),
    "every-hole-both-rims-r1": 16000 - 250 * PI - 4 * PI * (5 * ROUND_SECTION + ROUND_MOMENT),
    "every-hole-top-rim-chamfer-10-full-depth": 16000 - 250 * PI - PI * (5 + 10 / 3) * 10**2,
    "every-hole-top-rim-chamfer-9-9-fits": 16000 - 250 * PI - PI * (5 + 9.9 / 3) * 9.9**2,
    "every-hole-top-rim-r1": 16000 - 250 * PI - 2 * PI * (5 * ROUND_SECTION + ROUND_MOMENT),
    "every-hole-top-rim-r10-as-deep-as-plate": 16000 - 250 * PI - 2 * PI * (5 * 10**2 * ROUND_SECTION + 10**3 * ROUND_MOMENT),
    "every-l-bracket-both-bends-r3-r8-concentric": 7500 + 20 * (3**2 - 8**2) * ROUND_SECTION,
    "every-l-bracket-inside-bend-r3": 7500 + 20 * 3**2 * ROUND_SECTION,
    "every-l-bracket-outside-bend-r5": 7500 - 20 * 5**2 * ROUND_SECTION,
    "11774-shell-cone-apex-open-base": PI * 40 / 3 * (15**2 - (15 - math.sqrt(1825) / 20)**3 / 15),
    "1525-shell-box-with-rounds-chamfer-and-fillet": rounded_shell_box_volume(),
    "16878-shell-rounded-box-at-1e-4-scale": small_rounded_shell_volume(),
    "1972-shell-one-half-sphere-leaves-the-other": 2 * PI / 3 * (2 * 10**3 - 8**3),
    "2531-shell-point-pick-after-parameter-edit": 150 * 20**2 - 148 * 16**2,
    "3506-split-body-then-shell-both-halves": 2 * (40 * 30 * 10 - 36 * 26 * 8),
    "4009-closed-shell-internal-void": 40 * 30 * 12.5 - 35 * 25 * 7.5,
    "4010-shell-open-at-through-hole-wall": (40 * 30 - PI * 5**2) * 12.5 - (35 * 25 - PI * 5**2) * 7.5,
    "5326-thicken-l-sheet-into-its-inside-corner": (30 * 2 + 20 * 2 - 2 * 2) * 20,
    "566-shell-swept-bar-with-bend": 12 * (60 + 15 * PI) + 14,
}


def expected_value(expected, target):
    value = {"outcome": "solid", "volume_mm3": repr(target)}
    if isinstance(expected.get("body_count"), int):
        value["body_count"] = expected["body_count"]
    return value


def classify_volume(item, expected, judgement, reasons):
    if expected.get("outcome") in ("refused", "solid_or_refused"):
        reasons.append("refused")
    reasons = list(dict.fromkeys([*reasons, *judgement.get("reasons", [])]))
    target = VOLUME_TARGETS.get(item["id"])
    if not reasons and (target is None or not judgement.get("volume_basis")):
        if expected.get("source") == "analytic" and expected.get("volume_mm3") is not None:
            reasons = ["equivalence-unverified"]
        else:
            reasons = ["no-closed-form"]
    if "scope" in judgement:
        item["scope"] = judgement["scope"]
    item["reasons"] = reasons
    item["tier"] = "after-derivation" if reasons else "proposed"
    item["catallax"] = {"outcome": "to derive"} if reasons else expected_value(expected, target)
    return item


BLEND_OPS = ("blend_dropping", "chamfer_sides", "fillet_variable", "blend_setback_open")


SPLINE_SURFACES = {"spline", "rational_spline"}


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def surface_normal(surface, point):
    kind = surface["kind"]
    if kind == "plane":
        return cross(surface["u_axis"], surface["v_axis"])
    if kind not in {"sphere", "cylinder", "cone"}:
        return None
    frame = surface["frame"]
    offset = [p - o for p, o in zip(point, frame["origin"])]
    if kind == "sphere":
        return offset
    axis = cross(frame["x_axis"], frame["y_axis"])
    height = sum(a * d for a, d in zip(axis, offset))
    radial = [d - height * a for d, a in zip(offset, axis)]
    if kind == "cylinder":
        return radial
    slope = math.tan(surface["half_angle"]) * math.hypot(*radial)
    return [r - slope * a for r, a in zip(radial, axis)]


def parallel(a, b):
    scale = math.hypot(*a) * math.hypot(*b)
    return scale > 0 and math.hypot(*cross(a, b)) <= 1e-9 * scale


def continues_at(body, vertex, pair):
    a, b = pair
    uses_a, uses_b = a["uses"], b["uses"]
    if len(uses_a) != 2 or len(uses_b) != 2:
        return False
    for i, u in enumerate(uses_a):
        for j, v in enumerate(uses_b):
            if (u["face"], u["loop"]) != (v["face"], v["loop"]):
                continue
            along_a = a["vertices"][0] == vertex
            along_b = b["vertices"][0] == vertex
            if (along_a != u["upper"]) == (along_b != v["upper"]):
                continue
            point = body["vertices"][vertex]["point"]
            shared = surface_normal(body["faces"][u["face"]]["surface"], point)
            side_a = surface_normal(body["faces"][uses_a[1 - i]["face"]]["surface"], point)
            side_b = surface_normal(body["faces"][uses_b[1 - j]["face"]]["surface"], point)
            if shared and side_a and side_b and math.hypot(*shared) and not parallel(shared, side_a) and parallel(side_a, side_b):
                return True
    return False


def has_corner(body, indices):
    at_vertex = {}
    for index in indices:
        edge = body["edges"][index]
        for vertex in edge["vertices"]:
            at_vertex.setdefault(vertex, []).append(edge)
    for vertex, edges in at_vertex.items():
        if len(edges) == 1 or all(edge is edges[0] for edge in edges):
            continue
        if len(edges) != 2 or not continues_at(body, vertex, edges):
            return True
    return False


def surface_kind(surface):
    kind = surface["kind"]
    if kind not in SPLINE_SURFACES:
        return kind
    if kind == "rational_spline":
        points = [(x / w, y / w, z / w) for row in surface["homogeneous"] for x, y, z, w in row]
    else:
        points = [p for row in surface["points"] for p in row]
    origin = points[0]
    offsets = [tuple(x - o for x, o in zip(p, origin)) for p in points]
    axis = max(offsets, key=lambda v: math.hypot(*v))
    normal = max((cross(axis, v) for v in offsets), key=lambda v: math.hypot(*v))
    scale = math.hypot(*normal) * math.hypot(*axis)
    if all(abs(sum(n * x for n, x in zip(normal, v))) <= scale * 1e-12 for v in offsets):
        return "plane"
    return kind


def edge_contacts(body, indices, analytic_faces):
    contacts = []
    for index in indices:
        edge = body["edges"][index]
        faces = {
            analytic_faces.get(str(i)) or surface_kind(body["faces"][i]["surface"])
            for i in {use["face"] for use in edge["uses"]}
        }
        contacts.append((edge["curve"]["kind"], faces))
    return contacts


def blend_contacts(entry, operands, judgement):
    bodies = {name: name for name in operands}
    witnesses = judgement.get("contact_witnesses", {})
    analytic_faces = judgement.get("analytic_faces", {})
    for call in entry.get("calls") or []:
        op = call["op"]
        if op in ("copy", "tagged"):
            source = bodies.get(call["inputs"][0])
            if source is not None:
                bodies.setdefault(call["outputs"][0], source)
        if op not in BLEND_OPS:
            continue
        params = call.get("params") or {}
        kind = params.get("kind") or op
        operand = call["inputs"][0]
        source = bodies.get(operand)
        edges = params.get("edges", {}).get("picked") or []
        if source is not None and edges:
            indices = list(dict.fromkeys(e["index"] for e in edges))
            complete = True
        elif edges and operand in witnesses:
            source, index = witnesses[operand]
            indices = [index]
            complete = False
        else:
            yield call, kind, [], False, False
            continue
        body = operands[source]
        contacts = edge_contacts(body, indices, analytic_faces.get(source, {}))
        yield call, kind, contacts, complete, complete and len(indices) > 1 and has_corner(body, indices)


def fillet_entry(entry, operands, judged):
    case = entry["case"]
    judgement = judged.get(case, {})
    blends = list(blend_contacts(entry, operands, judgement))
    kinds = {kind for _, kind, _, _, _ in blends}
    chamfer = bool(kinds & {"chamfer", "chamfer_sides"})
    item = {
        "id": case,
        "source": f"{CASES}/fillets/{case}.json",
        "operation": "round and chamfer" if chamfer and "round" in kinds else "chamfer" if chamfer else "round",
    }
    description = f"{case} {entry.get('what') or ''}".lower()
    if not blends:
        item["trace"] = "missing"
    if "curvature" in kinds or (not blends and re.search(r"\bg2\b|curvature", description)):
        return {**item, "list": "6.13", "tier": "not-proposed", "where": "6.13-curvature"}
    if "fillet_variable" in kinds:
        return {**item, "list": "6.13", "tier": "not-proposed", "where": "6.13-variable"}
    if judgement.get("where") == "SolidDraft":
        return {**item, "list": "none", "tier": "not-proposed", "where": "SolidDraft"}

    spline_round = any(
        faces & SPLINE_SURFACES
        for _, kind, contacts, _, _ in blends if kind == "round"
        for _, faces in contacts
    )
    item["list"] = "6.2" if spline_round else "6.3"
    reasons = []
    if not blends:
        reasons.append("missing-trace")
    if any(not complete or any(not faces for _, faces in contacts) for _, _, contacts, complete, _ in blends):
        reasons.append("missing-contacts")
    if any(corner for _, _, _, _, corner in blends):
        reasons.append("corner")
    if any(
        faces - {"plane"} and not (curve == "circle" and faces == {"plane", "cylinder"})
        for _, kind, contacts, _, _ in blends if kind in {"chamfer", "chamfer_sides"}
        for curve, faces in contacts
    ):
        reasons.append("chamfer-curved")
    if any(kind == "chamfer_sides" and "angle" in (call["params"].get("second") or {}) for call, kind, _, _, _ in blends):
        reasons.append("chamfer-angle")
    return classify_volume(item, entry.get("expected") or {}, judgement, reasons)


SHELL_OPS = {"shell": "shell", "thicken": "thicken", "offset_faces": "offset face", "transform_face": "move face"}


def shell_entry(entry, judged):
    case = entry["case"]
    j = judged.get(case)
    if j is None:
        sys.exit(f"shell case {case} has no judgement in judgements.json")
    ops = [SHELL_OPS[c["op"]] for c in entry.get("calls") or [] if c["op"] in SHELL_OPS]
    item = {
        "id": case,
        "source": f"{CASES}/shell/{case}.json",
        "operation": ops[-1] if ops else "other",
    }
    if "where" in j:
        return {**item, "list": j["where"], "tier": "not-proposed", "where": j["where"]}
    return classify_volume({**item, "list": "6.3"}, entry.get("expected") or {}, j, [])


def extent_tests(src):
    lines = (src / EXTENT).read_text().splitlines()
    tests = []
    for i, line in enumerate(lines):
        if line.strip() == "#[test]":
            for j in range(i + 1, len(lines)):
                m = re.match(r"\s*fn\s+(\w+)", lines[j])
                if m:
                    tests.append(m.group(1))
                    break
    return tests


def agreement_status(data):
    encoded = json.dumps(data, sort_keys=True, separators=(",", ":")).encode("utf-8")
    if hashlib.sha256(encoded).hexdigest() == AGREED_LISTS_SHA256:
        return "agreed: the owner agreed these lists as proposed on 10 December 2026"
    return "proposed: the owner has not agreed these lists"


def build(src, judged):
    fillets = []
    for path in case_files(src, "fillets"):
        operands = path.with_suffix(".bodies.json.gz")
        if operands.exists():
            with gzip.open(operands, "rt") as stream:
                bodies = json.load(stream)
        else:
            bodies = {}
        fillets.append(fillet_entry(json.loads(path.read_text()), bodies, judged["fillets"]))
    shells = [shell_entry(json.loads(p.read_text()), judged["shell"]) for p in case_files(src, "shell")]
    extents = extent_tests(src)
    for area, ids in (("fillets", [i["id"] for i in fillets]), ("shell", [i["id"] for i in shells]), ("extent", extents)):
        if len(ids) != COUNTS[area] or len(set(ids)) != len(ids):
            sys.exit(f"{area}: expected {COUNTS[area]} unique cases at the pin")
        unused = set(judged["extent_notes" if area == "extent" else area]) - set(ids)
        if unused:
            sys.exit(f"judgements for {area} name cases the pin does not have: {sorted(unused)}")
    data = {
        "solidcraft": {"url": SOLIDCRAFT_URL.removesuffix(".git"), "commit": SOLIDCRAFT_COMMIT},
        "reasons": REASONS,
        "elsewhere": ELSEWHERE,
        "fillets": fillets,
        "shell": shells,
        "extent": extents,
    }
    return {"status": agreement_status(data), **data}


AREAS = (("fillets", "Fillet and chamfer cases"), ("shell", "Shell, offset and thicken cases"))
LISTS = (
    ("6.3 fillet and chamfer", "fillets", "6.3"),
    ("6.2 fillets on spline faces", "fillets", "6.2"),
    ("6.3 shell, offset and thicken", "shell", "6.3"),
)


def table(head, rows):
    out = ["| " + " | ".join(head) + " |", "| " + " | ".join("---" for _ in head) + " |"]
    out += ["| " + " | ".join(row) + " |" for row in rows]
    return out


def codes(item):
    return ", ".join(f"`{c}`" for c in item["reasons"])


def render(data, extent_notes):
    sc = data["solidcraft"]
    base = f"{sc['url']}/tree/{sc['commit']}"
    status = data["status"].partition(":")[0]
    extent_count = len(data["extent"])
    out = [f"# P2: {status} case lists for 6.3, 6.2 and 6.9", ""]
    if status == "agreed":
        out += [
            "Phase 6 addition P2, second part. **The owner agreed these lists as proposed",
            "on 10 December 2026.** The tier names below are those of the proposal. A note",
            "beside an extent test that suggests dropping or splitting it stays a note: the",
            f"agreed 6.9 list keeps all {extent_count} tests.",
        ]
    else:
        out += ["Phase 6 addition P2, second part. **These lists await owner agreement.**"]
    out += [
        "",
        f"Source: SolidCraft at [{sc['commit'][:12]}]({base}). The fillet, chamfer and shell",
        "cases are solidcore's operation-level corpus (Apache-2.0), in",
        f"`{CASES}/fillets` and `/shell`. The extent cases are the {extent_count} tests in",
        f"`{EXTENT}` (MIT OR Apache-2.0). The full data is in",
        "[p2-case-lists.json](p2-case-lists.json).",
        "",
        "To write the lists again from the pinned commit:",
        "",
        "```sh",
        "python3 -B tools/kernel-cases/lists.py",
        "```",
        "",
        "[tools/kernel-cases/README.md](../../tools/kernel-cases/README.md) explains the",
        "rules and the hand judgements behind them.",
        "",
        "## What this adds to the SSI baseline",
        "",
        "The [SSI corpus baseline](p2-ssi-corpus.md) already scores the 119 surface",
        "pairs that serve 6.2 and 6.4. This page adds the 6.3 fillet, chamfer and shell",
        "lists, the fillets on spline faces for 6.2, and the 6.9 extent list.",
        "",
        "P6 already uses its own corner cases on main, in",
        "`crates/catallax-features/tests/fixtures/chamfer-corners.json`. These lists",
        "leave them as they are and add no corner case to them.",
        "",
        "## How a case is sorted",
        "",
        "The following tiers apply to the kernel cases.",
        "",
        "- **Proposed.** The case has a closed-form volume for the same input and",
        "  operation in Catallax's recipe. The generator evaluates the closed form",
        "  from the dimensions rather than using the donor's recorded decimal.",
        "- **After derivation.** The case is a candidate and needs a Catallax value",
        "  or a named refusal. The reason codes explain the outstanding work.",
        "- **Not proposed.** The case belongs to another step or to SolidDraft.",
        "",
        "## Counts",
        "",
    ]
    rows = []
    for title, area, lst in LISTS:
        items = [i for i in data[area] if i["list"] == lst]
        rows.append([title, *(str(sum(1 for i in items if i["tier"] == t)) for t in TIERS[:2])])
    out += table(["List", "Proposed", "After derivation"], rows)
    out += ["", "Not proposed for these lists:", ""]
    out += table(["Source", "Cases", "Not proposed"], [
        [title, str(len(data[area])), str(sum(1 for i in data[area] if i["tier"] == "not-proposed"))]
        for area, title in AREAS
    ])
    out += ["", "## Reason codes", ""]
    out += table(["Code", "Meaning"], [[f"`{k}`", v] for k, v in data["reasons"].items()])
    out += ["", "## Where cases that are not proposed go", ""]
    out += table(["Code", "Meaning"], [[f"`{k}`", v] for k, v in data["elsewhere"].items()])
    for title, area, lst in LISTS:
        items = [i for i in data[area] if i["list"] == lst]
        proposed = [i for i in items if i["tier"] == "proposed"]
        later = [i for i in items if i["tier"] == "after-derivation"]
        out += ["", f"## {title}", "", f"### Proposed ({len(proposed)})", ""]
        out += table(["Case", "Operation", "Catallax volume (mm³)", "Bodies"],
                     [[f"`{i['id']}`", i["operation"], i["catallax"]["volume_mm3"],
                       str(i["catallax"].get("body_count", ""))] for i in proposed])
        out += ["", f"### After derivation ({len(later)})", ""]
        out += table(["Case", "Operation", "Reasons"],
                     [[f"`{i['id']}`", i["operation"], codes(i)] for i in later])
        scopes = [f"- `{i['id']}` {i['scope']}" for i in items if "scope" in i]
        if scopes:
            out += ["", *scopes]
    out += ["", f"## 6.9 extent ({extent_count} {status} tests)", ""]
    for name in data["extent"]:
        note = extent_notes.get(name)
        out.append(f"- `{name}`" + (f" {note}" if note else ""))
    for area, title in AREAS:
        rest = [i for i in data[area] if i["tier"] == "not-proposed"]
        out += ["", f"## {title} not proposed ({len(rest)})", ""]
        out += table(["Case", "Operation", "Goes to", "Trace"],
                     [[f"`{i['id']}`", i["operation"], f"`{i['where']}`", i.get("trace", "")] for i in rest])
    return "\n".join(out) + "\n"


def dump(data):
    return json.dumps(data, indent=1, ensure_ascii=False) + "\n"


def main():
    argparse.ArgumentParser(description=__doc__.split("\n\n")[0]).parse_args()
    judged = json.loads((HERE / "judgements.json").read_text())
    with tempfile.TemporaryDirectory(dir=ROOT, prefix=".p2-case-lists-") as scratch:
        src = pathlib.Path(scratch) / "solidcraft"
        fetch(src)
        data = build(src, judged)
    OUT_JSON.write_text(dump(data))
    OUT_MD.write_text(render(data, judged["extent_notes"]))
    print(f"wrote {OUT_JSON.relative_to(ROOT)} and {OUT_MD.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
