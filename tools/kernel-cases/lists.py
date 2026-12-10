#!/usr/bin/env python3
"""Write the proposed P2 case lists for phase 6 steps 6.3, 6.2 and 6.9.

Reads SolidCraft's fillet, chamfer and shell cases (solidcore's kernel case
corpus) and its extent tests at a pinned commit. Sorts each case by whether
Catallax's recipe definitions give the case's closed-form value, and writes
docs/evidence/p2-case-lists.json and docs/evidence/p2-case-lists.md.

    python3 -B tools/kernel-cases/lists.py                     # fetch the pin, write
    python3 -B tools/kernel-cases/lists.py --check             # fetch the pin, compare
    python3 -B tools/kernel-cases/lists.py --solidcraft PATH   # a checkout at the pin

Every list is a proposal for the owner to agree. Nothing here marks a list
agreed. See README.md in this folder.
"""
import argparse
import json
import pathlib
import re
import shutil
import subprocess
import sys
import tempfile

SOLIDCRAFT_URL = "https://github.com/tangency-labs/solidcraft.git"
# A full SHA: a short prefix could later match a crafted commit.
SOLIDCRAFT_COMMIT = "fa961941203541412a870b17e5c72b2e594794ad"
CASES = "solidcore/crates/solidcore/tests/kernel_cases"
KNOWN_FAILING = "solidcore/crates/solidcore/tests/kernel_cases_known_failing"
EXTENT = "crates/engine/src/extent_tests.rs"
COUNTS = {"fillets": 370, "shell": 72, "extent": 100}
ROOT = pathlib.Path(__file__).resolve().parents[2]
HERE = pathlib.Path(__file__).resolve().parent
OUT_JSON = ROOT / "docs/evidence/p2-case-lists.json"
OUT_MD = ROOT / "docs/evidence/p2-case-lists.md"

TIERS = ("proposed", "after-derivation", "not-proposed")

# Why a case's Catallax value is not the case's own closed form yet, or why
# Catallax's expected outcome differs from SolidCraft's.
REASONS = {
    "corner": "Selected edges meet at a vertex. Catallax's corner rules (RECIPE 4.5.1 and 4.6: a cliff closure by default, concave blends first at a mixed vertex, chamfer hull facets) can give a different solid from SolidCraft's Mitre, Swept, Roll-over or Setback corner. A tangent join gives the same solid in both, but still needs checking.",
    "radii": "One call uses more than one size. A Catallax fillet or chamfer step takes one size (RECIPE 4.5.1), so the case becomes ordered steps, and the corners where different sizes meet can change.",
    "chamfer-curved": "A chamfer meets a curved face. Catallax measures the setback in space from the edge (RECIPE 4.6). SolidCraft places it where a ball of that size touches, or at a fixed reference angle.",
    "chamfer-angle": "A distance-angle chamfer. The recipe takes two distances, so the angle has to become a second distance first.",
    "refused": "SolidCraft expects a refusal. Catallax's definition still defines a solid here (roll-over, the event radius or the regularised set), so the case needs Catallax's value or a named coverage refusal.",
    "no-closed-form": "The case records counts or an outcome only, with no closed-form volume to carry over.",
    "event-radius": "A contact reaches a convex boundary edge before the requested size. Catallax then builds the region at that event radius and reports the consumed face (RECIPE 4.5.1). SolidCraft builds as if the face went on.",
    "tangent-end": "The run ends where it meets a face or a round tangentially. Catallax takes one-sided limits there (RECIPE 4.5.1), so the end needs its own derivation.",
    "cliff": "The run reaches an earlier round narrower than its ball, where Catallax's cliff rule applies (RECIPE 4.5.1).",
    "continuation": "A chamfer contact leaves its face. Catallax continues it on the tube about the edge onto the neighbouring face (RECIPE 4.6).",
    "overlap": "Two selected runs overlap. Catallax's order-free set rule (RECIPE 4.5.1) decides which material stays.",
    "concave-kept": "A kept face has a concave edge or vertex. Catallax's distance shell puts an inner round of radius t there (RECIPE 4.7). SolidCraft's mitred shell is thicker there.",
    "open-rim": "A kept face meets an open face at more than 90 degrees inside the material, so the nearest kept point leaves the face. Catallax's cavity then has a pipe of radius t about that boundary edge (RECIPE 4.7).",
    "spline-wall": "A spline wall. The value waits on P9's certified offsets.",
    "sharp-sheet": "The thickened sheet has sharp seams. Catallax fills them with projection sectors (RECIPE 4.9).",
    "trimmed-limit": "Part of the profile misses the trimmed To face. RECIPE 4.1.2 uses the trimmed face, so Catallax refuses (features.limit-missed) where SolidCraft ends on the face's plane or on its surface carried on.",
    "limit-offset": "The case uses a To offset, which the recipe has no parameter for.",
    "thin-side": "SolidCraft refuses a second side of 1e-6 mm. In exact arithmetic that is a valid thin slab, so Catallax builds it.",
}

# Where a case goes when it is not proposed for this list.
ELSEWHERE = {
    "6.13-curvature": "Curvature-continuous blends (RECIPE 4.5.3), step 6.13.",
    "6.13-variable": "Variable-radius fillets (RECIPE 4.5.2), step 6.13.",
    "no-trace": "The record holds no traced kernel operation: an application-level entry.",
    "6.7": "Offset, replace, move or delete a face: a direct edit, step 6.7.",
    "no-shell": "No shell, offset or thicken call: a later Boolean on an earlier shelled body.",
    "6.3": "Not an extent case: an outward shell, which belongs with the 6.3 shell cases.",
    "revolve-to": "Revolve up to a face. The recipe's revolve has no limit face, and 6.9 covers extrusion only.",
    "limit-offset": "Needs a recipe change first: the recipe has no To offset.",
    "SolidDraft": "Application behaviour (picks, saving, undo, construction geometry, design versions). It belongs to SolidDraft's half of P2.",
}

CURVED = re.compile(
    r"cylind|cone|conical|spher|torus|toroid|spline|loft|bspline|nurbs|revolv|hole|bore|boss|round|"
    r"\barc\b|circle|circular|disc|ring|\bpin|post|\brod|tube|pipe|counterbore|countersink|dome|capsule|vase|cup|bowl"
)
SPLINE = re.compile(r"spline|loft")


def git(*args, cwd=None):
    return subprocess.run(["git", *args], cwd=cwd, check=True, capture_output=True, text=True).stdout.strip()


def fetch(dest):
    """Check out the files the lists read, at the pinned commit; data only,
    nothing in the checkout runs."""
    dest.mkdir(parents=True)
    git("init", "--quiet", cwd=dest)
    git("remote", "add", "origin", SOLIDCRAFT_URL, cwd=dest)
    git("sparse-checkout", "set", "--no-cone",
        f"/{CASES}/fillets/*.json", f"/{CASES}/shell/*.json", f"/{KNOWN_FAILING}/", f"/{EXTENT}", cwd=dest)
    git("fetch", "--quiet", "--depth=1", "--filter=blob:none", "--no-tags", "origin", SOLIDCRAFT_COMMIT, cwd=dest)
    git("-c", "advice.detachedHead=false", "checkout", "--quiet", "--detach", SOLIDCRAFT_COMMIT, cwd=dest)


def pinned(path):
    if git("rev-parse", "HEAD", cwd=path) != SOLIDCRAFT_COMMIT:
        sys.exit(f"{path} is not at SolidCraft {SOLIDCRAFT_COMMIT}")
    return path


def case_files(src, area):
    folder = src / CASES / area
    return sorted(p for p in folder.glob("*.json") if not p.name.endswith(".bodies.json"))


def known_failing(src):
    folder = src / KNOWN_FAILING
    return {f"{p.parent.name}/{p.stem}" for p in folder.glob("*/*.json")}


def volume(expected):
    v = expected.get("volume_mm3")
    if isinstance(v, (int, float)) and not isinstance(v, bool):
        return repr(v)
    if isinstance(v, list) and len(v) == 2:
        return f"{v[0]!r} to {v[1]!r}"
    return None


def expected_value(expected, outcome="solid"):
    value = {"outcome": outcome}
    v = volume(expected)
    if v is not None:
        value["volume_mm3"] = v
    if isinstance(expected.get("body_count"), int):
        value["body_count"] = expected["body_count"]
    return value


def solidcraft_side(entry, failing):
    rig = entry.get("rig") or {}
    return {
        "expected": (entry.get("expected") or {}).get("source", "none"),
        "status": rig.get("status") or "not run",
        "known_failing": f"{entry['area']}/{entry['case']}" in failing,
    }


def ends(edge):
    return {tuple(round(c, 5) for c in p) for p in edge.get("at") or []}


def has_corner(call):
    seen = {}
    for edge in (call.get("params") or {}).get("edges", {}).get("picked") or []:
        for p in ends(edge):
            seen[p] = seen.get(p, 0) + 1
    return any(n >= 2 for n in seen.values())


BLEND_OPS = ("blend_dropping", "chamfer_sides", "fillet_variable", "blend_setback_open")


def fillet_entry(entry, failing, judged):
    calls = [c for c in entry.get("calls") or [] if c["op"] in BLEND_OPS]
    kinds = []
    for c in calls:
        k = (c.get("params") or {}).get("kind") or c["op"]
        if k not in kinds:
            kinds.append(k)
    case = entry["case"]
    what = (entry.get("what") or "").lower()
    expected = entry.get("expected") or {}
    item = {
        "id": case,
        "source": f"{CASES}/fillets/{case}.json",
        "solidcraft": solidcraft_side(entry, failing),
    }
    chamfer = any("chamfer" in k for k in kinds)
    item["operation"] = "round and chamfer" if chamfer and "round" in kinds else "chamfer" if chamfer else "round"
    if not calls:
        return {**item, "list": "none", "tier": "not-proposed", "where": "no-trace"}
    if "curvature" in kinds or re.search(r"\bg[234]\b|curvature", case):
        return {**item, "list": "6.13", "tier": "not-proposed", "where": "6.13-curvature"}
    if "fillet_variable" in kinds or "variable" in case:
        return {**item, "list": "6.13", "tier": "not-proposed", "where": "6.13-variable"}
    reasons = []
    if any(has_corner(c) for c in calls):
        reasons.append("corner")
    if any(len(set((c.get("params") or {}).get("sizes") or [])) > 1 for c in calls):
        reasons.append("radii")
    if chamfer and CURVED.search(f"{case} {what}"):
        reasons.append("chamfer-curved")
    if any(c["op"] == "chamfer_sides" and "angle" in (c["params"].get("second") or {}) for c in calls):
        reasons.append("chamfer-angle")
    if expected.get("outcome") in ("refused", "solid_or_refused"):
        reasons.append("refused")
    elif expected.get("source") != "analytic" or volume(expected) is None:
        reasons.append("no-closed-form")
    for r in (judged.get(case) or {}).get("reasons", []):
        if r not in reasons:
            reasons.append(r)
    item["list"] = "6.2" if SPLINE.search(f"{case} {what}") else "6.3"
    item["reasons"] = reasons
    if reasons:
        item["tier"] = "after-derivation"
        item["catallax"] = {"outcome": "to derive"}
    else:
        item["tier"] = "proposed"
        item["catallax"] = expected_value(expected)
    if (judged.get(case) or {}).get("note"):
        item["note"] = judged[case]["note"]
    return item


SHELL_OPS = {"shell": "shell", "thicken": "thicken", "offset_faces": "offset face", "transform_face": "move face"}


def shell_entry(entry, failing, judged):
    case = entry["case"]
    j = judged.get(case)
    if j is None:
        sys.exit(f"shell case {case} has no judgement in judgements.json")
    ops = [SHELL_OPS[c["op"]] for c in entry.get("calls") or [] if c["op"] in SHELL_OPS]
    item = {
        "id": case,
        "source": f"{CASES}/shell/{case}.json",
        "operation": ops[-1] if ops else "other",
        "solidcraft": solidcraft_side(entry, failing),
        "list": "6.3" if j["tier"] != "not-proposed" else j.get("where", "none"),
        "tier": j["tier"],
    }
    if j["tier"] == "not-proposed":
        item["where"] = j["where"]
        return item
    item["reasons"] = list(j.get("reasons", []))
    if j["tier"] == "proposed":
        item["catallax"] = expected_value(entry.get("expected") or {})
    else:
        item["catallax"] = {"outcome": "to derive"}
    return item


def extent_tests(src):
    lines = (src / EXTENT).read_text().splitlines()
    tests = []
    for i, line in enumerate(lines):
        if line.strip() == "#[test]":
            for j in range(i + 1, len(lines)):
                m = re.match(r"\s*fn\s+(\w+)", lines[j])
                if m:
                    tests.append((m.group(1), j + 1))
                    break
    return tests


def extent_entry(name, line, judged):
    j = judged.get(name)
    if j is None:
        sys.exit(f"extent test {name} has no judgement in judgements.json")
    item = {"id": name, "source": f"{EXTENT}#L{line}", "operation": "extent", "tier": j["tier"]}
    if j["tier"] == "not-proposed":
        item["list"] = "none"
        item["where"] = j["where"]
        return item
    item["list"] = "6.9"
    item["reasons"] = list(j.get("reasons", []))
    item["catallax"] = {"outcome": j.get("catallax", "to derive")}
    if j.get("note"):
        item["note"] = j["note"]
    return item


def build(src):
    judged = json.loads((HERE / "judgements.json").read_text())
    failing = known_failing(src)
    fillets = [fillet_entry(json.loads(p.read_text()), failing, judged["fillets"]) for p in case_files(src, "fillets")]
    shells = [shell_entry(json.loads(p.read_text()), failing, judged["shell"]) for p in case_files(src, "shell")]
    extents = [extent_entry(n, line, judged["extent"]) for n, line in extent_tests(src)]
    for area, items in (("fillets", fillets), ("shell", shells), ("extent", extents)):
        if len(items) != COUNTS[area]:
            sys.exit(f"{area}: {len(items)} cases at the pin, expected {COUNTS[area]}")
    for area, items in (("fillets", fillets), ("shell", shells), ("extent", extents)):
        unused = set(judged[area]) - {i["id"] for i in items}
        if unused:
            sys.exit(f"judgements for {area} name cases the pin does not have: {sorted(unused)}")
    return {
        "status": "proposed: the owner has not agreed these lists",
        "solidcraft": {"url": SOLIDCRAFT_URL.removesuffix(".git"), "commit": SOLIDCRAFT_COMMIT},
        "reasons": REASONS,
        "elsewhere": ELSEWHERE,
        "fillets": fillets,
        "shell": shells,
        "extent": extents,
    }


AREAS = (("fillets", "Fillet and chamfer cases"), ("shell", "Shell, offset and thicken cases"), ("extent", "Extent tests"))
LISTS = (
    ("6.3 fillet and chamfer", "fillets", "6.3"),
    ("6.2 fillets on spline faces", "fillets", "6.2"),
    ("6.3 shell, offset and thicken", "shell", "6.3"),
    ("6.9 extent", "extent", "6.9"),
)


def sc_cell(item):
    sc = item.get("solidcraft")
    if not sc:
        return ""
    text = sc["status"]
    if sc["known_failing"]:
        text += ", known failing"
    return text


def table(head, rows):
    out = ["| " + " | ".join(head) + " |", "| " + " | ".join("---" for _ in head) + " |"]
    out += ["| " + " | ".join(row) + " |" for row in rows]
    return out


def codes(item, key="reasons"):
    return ", ".join(f"`{c}`" for c in item.get(key) or []) or "none"


def value_cells(item):
    c = item["catallax"]
    if c["outcome"] == "solid" and "volume_mm3" in c:
        return [c["volume_mm3"], str(c.get("body_count", ""))]
    return [c["outcome"], str(c.get("body_count", ""))]


def render(data):
    sc = data["solidcraft"]
    base = f"{sc['url']}/tree/{sc['commit']}"
    out = [
        "# P2: proposed case lists for 6.3, 6.2 and 6.9",
        "",
        "Phase 6 addition P2, second part. **These lists are proposals. The owner has",
        "not agreed any of them**, and no lane may treat a case here as agreed until the",
        "owner does.",
        "",
        f"Source: SolidCraft at [{sc['commit'][:12]}]({base}). The fillet, chamfer and shell",
        "cases are solidcore's operation-level corpus (Apache-2.0), in",
        f"`{CASES}/fillets` and `/shell`. The extent cases are the 100 tests in",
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
        "pairs that serve 6.2 and 6.4. The research report names no other 6.2 or 6.4",
        "list. This page adds the 6.3 fillet and chamfer list, the 6.3 shell list, the",
        "fillets on spline faces (the fillet half of 6.2) and the 6.9 extent list.",
        "",
        "P6 already uses its own corner cases on main, in",
        "`crates/catallax-features/tests/fixtures/chamfer-corners.json`. These lists",
        "leave them as they are and add no corner case to them.",
        "",
        "## How a case is sorted",
        "",
        "- **Proposed.** Catallax's recipe definition gives the value stated here. For a",
        "  fillet, chamfer, shell or thicken case, that is the case's own closed-form",
        "  volume and body count, carried over only where Catallax's definition and the",
        "  one the closed form used agree. The source derives each value by hand, never",
        "  from a kernel. Face, edge and vertex counts are not carried, because each",
        "  kernel merges faces its own way. For an extent test, the value is the",
        "  outcome: a solid as the test computes it, or a refusal.",
        "- **After derivation.** The case belongs on the list, but a Catallax rule",
        "  differs from the one the closed form used, or the case has no closed form.",
        "  The reason codes name the rule. The case can join the agreed list once its",
        "  Catallax value is derived.",
        "- **Not proposed.** The case belongs to another step or to SolidDraft.",
        "",
        "A proposed extent test with a reason code expects a different outcome from",
        "SolidCraft's. The SolidCraft column gives the case's status in SolidCraft's",
        "own rig at the pin, and whether its known-failing list names the case.",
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
        if area == "extent":
            out += table(["Test", "Catallax outcome", "Differs from SolidCraft", "Note"],
                         [[f"`{i['id']}`", i["catallax"]["outcome"], codes(i), i.get("note", "")] for i in proposed])
        else:
            out += table(["Case", "Operation", "Catallax volume (mm³)", "Bodies", "SolidCraft"],
                         [[f"`{i['id']}`", i["operation"], *value_cells(i), sc_cell(i)] for i in proposed])
        out += ["", f"### After derivation ({len(later)})", ""]
        out += table(["Case", "Operation", "Reasons", "SolidCraft"],
                     [[f"`{i['id']}`", i["operation"], codes(i), sc_cell(i) or i.get("note", "")] for i in later])
    for area, title in AREAS:
        rest = [i for i in data[area] if i["tier"] == "not-proposed"]
        out += ["", f"## {title} not proposed ({len(rest)})", ""]
        out += table(["Case", "Operation", "Goes to"], [[f"`{i['id']}`", i["operation"], f"`{i['where']}`"] for i in rest])
    return "\n".join(out) + "\n"


def dump(data):
    return json.dumps(data, indent=1, ensure_ascii=False) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--solidcraft", type=pathlib.Path, help="a SolidCraft checkout at the pinned commit")
    parser.add_argument("--check", action="store_true", help="compare with the committed files instead of writing")
    args = parser.parse_args()
    scratch = None
    try:
        if args.solidcraft:
            src = pinned(args.solidcraft.resolve())
        else:
            scratch = pathlib.Path(tempfile.mkdtemp(prefix="p2-case-lists-"))
            src = scratch / "solidcraft"
            fetch(src)
            pinned(src)
        data = build(src)
    finally:
        if scratch:
            shutil.rmtree(scratch, ignore_errors=True)
    text_json, text_md = dump(data), render(data)
    if args.check:
        stale = [p.name for p, t in ((OUT_JSON, text_json), (OUT_MD, text_md)) if not p.exists() or p.read_text() != t]
        if stale:
            sys.exit(f"out of date: {', '.join(stale)}; run tools/kernel-cases/lists.py")
        print("p2 case lists match the pinned commit")
        return
    OUT_JSON.write_text(text_json)
    OUT_MD.write_text(text_md)
    print(f"wrote {OUT_JSON.relative_to(ROOT)} and {OUT_MD.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
