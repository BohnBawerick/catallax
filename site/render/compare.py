#!/usr/bin/env python3
"""Import the kernel comparison run and render site/compare.html and index.html.

Usage:
  python3 -B site/render/compare.py --import-run RAW_DIR \
      --soliddraft SOLIDDRAFT_TIMING.json --measured-on "1 January 2027" \
      --machine "Oracle Cloud worker, 36 OCPU, one pinned core"
  python3 -B site/render/compare.py --check

--import-run reads the raw output of tools/kernel-site/measure.py and
tools/kernel-site/soliddraft_steps.py, writes site/compare-results.json, the
public raw file docs/evidence/v0.9.0-comparison.json and docs/evidence/v0.9.0-comparison.md,
then renders site/compare.html and replaces the comparison summary in
site/index.html.  --check verifies the generated page and homepage summary
against the committed projection.
"""
from __future__ import annotations

import argparse
import json
import math
import re
import sys
from html import escape
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SITE = ROOT / "site"
sys.path.insert(0, str(ROOT / "tools/kernel-site"))
sys.path.insert(0, str(SITE / "render"))
import cases  # noqa: E402
import pages  # noqa: E402

REPO = "https://github.com/BohnBawerick/catallax"
RAW_BLOB = REPO + "/blob/main/docs/evidence/"
DATA_PATH = SITE / "compare-results.json"
PAGE_PATH = SITE / "compare.html"
INDEX_PATH = SITE / "index.html"
RAW_PATH = ROOT / "docs/evidence/v0.9.0-comparison.json"
NOTE_PATH = ROOT / "docs/evidence/v0.9.0-comparison.md"

KERNEL_ORDER = ["catallax", "occt", "solidcraft"]
KERNEL_NAMES = {
    "catallax": "Catallax 0.9.0",
    "occt": "OpenCASCADE 8.0.1.2.0",
    "solidcraft": "SolidCraft v0.79.0",
}
KERNEL_SHORT = {"catallax": "Catallax", "occt": "OpenCASCADE", "solidcraft": "SolidCraft"}

# Lines whose titles are fixed in cases.py, mapped to their ids.
LINE_TITLES = dict(cases.LINES)
LINE_ORDER = [name for name, _ in cases.LINES]


def sanitize(value):
    if isinstance(value, str):
        value = re.sub(r"/home/[^\s\"']+", "<path>", value)
        value = re.sub(r"file://[^\s\"']+", "file://<path>", value)
        value = value.replace("http://127.0.0.1", "<local>")
        value = value.replace(str(ROOT), "<repo>")
        return value
    if isinstance(value, list):
        return [sanitize(item) for item in value]
    if isinstance(value, dict):
        return {key: sanitize(item) for key, item in value.items()}
    return value


def shown(value):
    s = str(value)
    s = s.replace("tools/guard/list", "guard list")
    s = s.replace("parts/fillets/cases.jsonl", "fillet cases")
    s = s.replace("RECIPE.md 4.5.3", "recipe section 4.5.3")
    s = re.sub(r"\bDraft\b", "Taper", s)
    s = re.sub(r"\bdraft\b", "taper", s)
    return escape(s)


def short_outcome(check, result):
    if check.get("pass"):
        if check.get("reason") == "refused as required":
            return "refused as required"
        if "second program" in (check.get("reason") or ""):
            return "yes*"
        return "yes"
    status = result.get("status")
    reason = check.get("reason") or ""
    detail = str(check.get("detail") or result.get("error") or result.get("reason")
                 or result.get("section_error") or result.get("iges_error") or "")
    if status == "not_expressible":
        return "not expressible"
    if status == "failed":
        low = detail.lower()
        if "fillet not done" in low:
            return "fillet failed"
        if "smlib" in low:
            return "loose input refused"
        return "operation failed"
    if reason == "expected refusal":
        return "answered where refusal required"
    if reason == "no stated error bound":
        return "no stated error bound"
    if reason == "no IGES exported":
        return "no IGES written"
    if reason == "IGES volume differs":
        return "IGES volume differs"
    if reason in ("outside volume differs", "claimed volume differs", "mirrored volume differs"):
        return "volume differs"
    if reason == "STEP invalid or wrong solid count":
        solids = check.get("solids")
        return f"{solids} solids" if isinstance(solids, int) else "wrong solid count"
    if reason in ("STEP invalid or not one solid", "STEP invalid or too many bodies", "STEP invalid"):
        solids = check.get("solids")
        if isinstance(solids, int) and solids != 1:
            return f"{solids} solids" if solids > 1 else "no solid"
        return "invalid STEP"
    if reason in ("hollow volume not reduced within bounds",):
        return "volume not reduced"
    if reason in ("hollow outer bounds changed", "outer bounds changed"):
        return "outer bounds changed"
    if reason in ("drawing outline has a gap",):
        return "drawing outline has a gap"
    if reason in ("drawing extends outside filled mesh",):
        return "drawing outside filled mesh"
    if reason in ("drawing has no hidden lines",):
        return "no hidden lines"
    if reason == "no status":
        return "no answer"
    if status == "refused":
        return "refused"
    if status == "timeout":
        return "timeout"
    return reason or status or "failed"


REFUSAL_CAUSES = {
    "import.not-solid": "the file's faces and edges do not meet closely enough for a sealed solid",
    "import.unsupported": "the file has a face or surface the importer does not support",
    "fillet.unsupported-topology": "rounding refused an edge topology it cannot construct",
    "fillet.unsupported-overflow": "rounding refused because a neighbouring face cuts the blend",
    "fillet.radius-too-large": "the 1 mm rounding radius is too large for this edge",
    "fillet.unsupported-contact": "rounding refused a freeform face contact it does not construct",
    "intersect.traced-pair-required": "rounding refused a curved face intersection it cannot trace",
    "intersect.parametric-surface": "spring union refused a spline wall section it cannot intersect",
    "distance.cylinder-domain": "hollow refused a cylinder offset whose domain does not fit",
    "tolerant.too-thick": "hollow refused because a 1 mm wall does not fit this part",
    "draft.unsupported-arrangement": "draft refused after a round because the rounded faces need a construction it does not have",
    "intersect.unsupported-pair": "the section cut refused a surface pair it cannot intersect",
    "iges.unrepresentable-definition": "the IGES writer cannot represent the cone's rational slope",
}


def plain_cause(check, result):
    reason = check.get("reason") or ""
    detail = str(check.get("detail") or result.get("error") or result.get("reason") or "")
    if isinstance(result.get("refusal"), dict) and result["refusal"].get("code"):
        code = result["refusal"]["code"]
    else:
        code = ""
        for pattern in (r'"code"\s*:\s*"([^"]+)"', r'code:\s*"([^"]+)"'):
            m = re.search(pattern, detail)
            if m:
                code = m.group(1)
                break
    if code in REFUSAL_CAUSES:
        return REFUSAL_CAUSES[code]
    if code:
        return f"refused by Catallax ({code})"
    if reason == "expected refusal":
        return "the geometry cannot fit this operation, so the program should have refused"
    if reason == "claimed volume differs":
        return "the volume the program reports differs from the fixed reference"
    if reason in ("outside volume differs", "mirrored volume differs"):
        return "the exported shape's volume differs from the fixed formula"
    if reason == "STEP invalid or wrong solid count":
        solids = check.get("solids")
        allowed = check.get("allowed") or []
        return (f"the exported STEP contains {solids} solids where {allowed} are required"
                if isinstance(solids, int) else "the exported STEP has the wrong number of solids")
    if reason in ("STEP invalid or not one solid", "STEP invalid or too many bodies", "STEP invalid"):
        solids = check.get("solids")
        if solids == 0:
            return "the exported STEP contains no solid"
        if isinstance(solids, int) and solids > 1:
            return f"the exported STEP contains {solids} solids instead of one"
        return "the exported STEP is invalid"
    if reason == "hollow outer bounds changed":
        return "the hollowed part moves outside the input's outer bounds"
    if reason == "hollow volume not reduced within bounds":
        return "the hollowed part does not remove the expected material"
    if reason == "drawing outline has a gap":
        return ("the visible drawing outline has a gap against the filled mesh"
                + (f" ({check.get('detail')})" if check.get("detail") else ""))
    if reason == "drawing extends outside filled mesh":
        return ("the drawing has visible lines outside the filled mesh"
                + (f" ({check.get('detail')})" if check.get("detail") else ""))
    if reason == "drawing has no hidden lines":
        return "the drawing shows no hidden lines"
    if reason == "section length differs":
        code = ""
        for pattern in (r'"code"\s*:\s*"([^"]+)"', r'code:\s*"([^"]+)"'):
            m = re.search(pattern, detail)
            if m:
                code = m.group(1)
                break
        if code in REFUSAL_CAUSES:
            return REFUSAL_CAUSES[code]
        if result.get("section_lengths") == [None]:
            return "the section returned no length"
    if reason == "no STEP exported":
        return "no STEP file was written"
    if reason == "no hidden lines":
        return "the drawing shows no hidden lines"
    if reason == "second program could not open saved STEP":
        return "the second program could not open the saved STEP"
    if reason == "no IGES exported":
        return "no IGES file was written"
    if reason == "IGES volume differs":
        return "the IGES file's volume differs from the formula"
    if result.get("status") == "not_expressible":
        return detail or "not expressible in this program"
    if result.get("status") == "failed":
        return detail[:180] if detail else "the operation failed"
    if detail and not detail.lstrip().startswith("{"):
        return detail[:180]
    return reason or result.get("status") or "failed"


def load_raw(raw_dir, soliddraft_path, labels, measured_on, machine_note):
    raw_dir = Path(raw_dir)
    meta = json.loads((raw_dir / "run-meta.json").read_text())
    cap = json.loads((raw_dir / "capability.json").read_text())
    timing = json.loads((raw_dir / "timing-summary.json").read_text())
    opening = json.loads((raw_dir / "opening-summary.json").read_text())
    opening_files = {}
    for kernel in KERNEL_ORDER:
        path = raw_dir / f"opening-{kernel}.jsonl"
        rows = {}
        if path.exists():
            for line in path.read_text().splitlines():
                if line.strip():
                    item = json.loads(line)
                    rows[item["model_id"]] = {
                        "model_id": item["model_id"],
                        "sha256": item.get("sha256"),
                        "bytes": item.get("bytes"),
                        "status": item.get("status"),
                        "seconds": item.get("seconds"),
                        "timeout": item.get("timeout", False),
                    }
        opening_files[kernel] = list(rows.values())
    sd = json.loads(Path(soliddraft_path).read_text())

    lines = []
    totals = {kernel: {"passed": 0, "total": 0} for kernel in KERNEL_ORDER}
    for line_id in LINE_ORDER:
        line_cases = [case for case in cases.CASES if case["line"] == line_id]
        line_record = {
            "id": line_id,
            "title": LINE_TITLES[line_id],
            "cases": [],
            "counts": {kernel: {"passed": 0, "total": 0} for kernel in KERNEL_ORDER},
        }
        for case in line_cases:
            case_record = {
                "id": case["id"],
                "title": case["title"],
                "kind": case["kind"],
                "op": case["params"].get("op"),
                "model_id": case["params"].get("model_id"),
                "method": case["truth"]["method"],
                "expected": case["expected"],
                "tol_rel": case["truth"]["tol_rel"],
                "tol_abs": case["truth"]["tol_abs"],
                "kernels": {},
            }
            for _proof_key in ("proof", "base_volume_proof"):
                if case["params"].get(_proof_key):
                    case_record[_proof_key] = sanitize(case["params"][_proof_key])
            if case["params"].get("expect"):
                case_record["expect"] = case["params"]["expect"]
            if case["params"].get("allow_solids"):
                case_record["allow_solids"] = case["params"]["allow_solids"]
            for kernel in KERNEL_ORDER:
                item = cap.get(case["id"] + "/" + kernel)
                if not item:
                    continue
                result = item["result"]
                check = item["check"]
                outcome = short_outcome(check, result)
                passed = bool(check.get("pass"))
                if (case["kind"] == "public_op" and case["params"].get("op") == "mirror_unite"
                        and not passed and "one solid" in str(check.get("reason") or "")):
                    outcome = "not one solid after unite"
                case_record["kernels"][kernel] = {
                    "pass": passed,
                    "outcome": outcome,
                    "reason": check.get("reason"),
                    "cause": sanitize(plain_cause(check, result)) if not passed else "",
                    "detail": sanitize(str(check.get("detail") or result.get("error") or result.get("reason") or ""))[:220],
                }
                line_record["counts"][kernel]["total"] += 1
                totals[kernel]["total"] += 1
                if passed:
                    line_record["counts"][kernel]["passed"] += 1
                    totals[kernel]["passed"] += 1
            line_record["cases"].append(case_record)
        lines.append(line_record)

    jobs = []
    for job in cases.TIMING_JOBS:
        item = timing["jobs"].get(job["id"], {})
        job_record = {"id": job["id"], "title": job["title"], "kernels": {}}
        for kernel in KERNEL_ORDER:
            data = item.get("kernels", {}).get(kernel, {})
            job_record["kernels"][kernel] = {
                "median_ms": data.get("ms_median"),
                "samples_ms": data.get("samples_ms") or [],
                "failures": sanitize(data.get("failures") or []),
            }
        jobs.append(job_record)

    sd_steps = []
    for name in ["new part", "sketch and extrude a plate", "round an edge",
                 "drill a hole", "check the part", "save STEP", "reopen and measure"]:
        item = sd["summary"].get(name, {})
        sd_steps.append({
            "name": name,
            "median_ms": item.get("median_ms"),
            "samples_ms": item.get("samples_ms") or [],
        })

    data = {
        "format": "catallax-kernel-site-comparison/1",
        "measured_on": measured_on,
        "labels": {
            "catallax": labels.get("catallax_label", "0.9.0"),
            "catallax_revision": labels.get("catallax_revision", ""),
            "catallax_note": labels.get("catallax_note", ""),
            "occt": labels.get("occt_version", "8.0.1.2.0"),
            "solidcraft": labels.get("solidcraft_version", "v0.79.0"),
            "soliddraft": "v0.11.2",
            "timings_note": labels.get("timings_note", ""),
            "timings_revision": labels.get("timings_revision", ""),
        },
        "machine": {
            "description": machine_note,
            "cpu": meta["machine"].get("cpu"),
            "cpus": meta["machine"].get("cpus"),
            "core": meta["settings"].get("core"),
            "loadavg_start": meta["machine"].get("loadavg_start"),
            "loadavg_end": (opening.get("solidcraft") or opening.get("catallax") or {}).get("loadavg_end"),
        },
        "lines": lines,
        "totals": totals,
        "timing": {"repeats": timing.get("repeats", 3), "jobs": jobs},
        "opening": {
            "files": 300,
            "limit_s": 30.0,
            "kernels": {
                kernel: {
                    key: opening.get(kernel, {}).get(key)
                    for key in ("opened", "timeouts", "failed", "median_s", "p90_s", "max_s")
                }
                for kernel in KERNEL_ORDER
            },
        },
        "soliddraft": {"version": "v0.11.2", "steps": sd_steps},
        "raw_data": "docs/evidence/v0.9.0-comparison.json",
        "method_doc": "docs/evidence/v0.9.0-comparison.md",
    }
    public_cap = {}
    for key, item in cap.items():
        case = item["case"]
        kernel = item["kernel"]
        public_cap[case["id"] + "/" + kernel] = {
            "line": case["line"],
            "case": case["id"],
            "kernel": kernel,
            "status": item["result"].get("status"),
            "pass": item["check"].get("pass"),
            "reason": item["check"].get("reason"),
            "detail": item["check"].get("detail") or item["result"].get("error") or item["result"].get("reason"),
            "measured": item["check"].get("measured_volume",
                       item["check"].get("got", item["result"].get("volume"))),
            "expected": case.get("expected"),
            "check": item["check"],
            **({"expect": case["params"]["expect"]} if case["params"].get("expect") else {}),
            **({"proof": sanitize(case["params"]["proof"])} if case["params"].get("proof") else {}),
            **({"base_volume_proof": sanitize(case["params"]["base_volume_proof"])}
               if case["params"].get("base_volume_proof") else {}),
        }
    public_raw = sanitize({
        "format": "catallax-kernel-site-comparison-raw/1",
        "measured_on": measured_on,
        "labels": data["labels"],
        "machine": data["machine"],
        "capability": public_cap,
        "timing": timing,
        "opening": {
            "summary": opening,
            "files": opening_files,
        },
        "soliddraft": sd,
    })
    return data, public_raw


def fmt_s(value):
    return "—" if value is None else f"{value:.3g}"


def fmt_ms(value):
    if value is None:
        return "—"
    if value >= 100:
        return f"{value:.0f} ms"
    if value >= 1:
        return f"{value:.2f} ms".replace(".00", "")
    return f"{value:.3f} ms"


def load1(value):
    if isinstance(value, list) and value:
        value = value[0]
    if isinstance(value, (int, float)):
        return f"{value:.2f}"
    return "—"


def link(text, href):
    return f'<a href="{escape(href)}">{text}</a>'


def raw_link(text, anchor=""):
    return link(text, RAW_BLOB + "v0.9.0-comparison.json" + anchor)


def method_link(text, anchor=""):
    return link(text, RAW_BLOB + "v0.9.0-comparison.md" + anchor)


def bar(value, scale, unit="ms", digits=None):
    if value is None:
        return '<span class="unmeasured">not timed</span>'
    ratio = max(0.012, min(1.0, value / scale if scale else 0.0))
    text = fmt_ms(value) if unit == "ms" else fmt_s(value) + " s"
    return (f'<span class="num-bar" style="--v:{ratio:.3f}">'
            f'<b>{text}</b><i></i></span>')


LINE_LABEL = {
    "open": "Open STEP and IGES files",
    "save": "Save files another program opens",
    "opened": "Edit opened parts and move faces",
    "booleans": "Cut, unite, drill and mirror",
    "rounds": "Round edges and rims",
    "corners": "Rounds where edges meet",
    "hollow": "Hollow and thicken",
    "draft": "Taper a shape",
    "deform": "Bend and twist",
    "loft": "Loft, sweep, spring and thread",
    "freeform": "Freeform shapes",
    "views": "Sections and hidden-line drawings",
    "weight": "Weight with a stated error",
}


def render_page(data):
    labels = data["labels"]
    totals = data["totals"]
    machine = data["machine"]
    total_cases = totals["catallax"]["total"]
    sentence = (
        f'Catallax {escape(labels["catallax"])}, OpenCASCADE {escape(labels["occt"])} '
        f'and SolidCraft {escape(labels["solidcraft"])} ran the same {total_cases} fixed cases, '
        f'ten ordinary jobs and 300 public STEP files; a case counts only when the outside '
        f'check fixed before the run passes.'
    )

    rows = []
    line_count = {line["id"]: line for line in data["lines"]}
    display_order = [line["id"] for line in data["lines"]]
    for line in data["lines"]:
        counts = line["counts"]
        best = max(counts[k]["passed"] for k in KERNEL_ORDER)
        cells = []
        for k in KERNEL_ORDER:
            passed = counts[k]["passed"]
            total = counts[k]["total"]
            mark = '<span class="best-mark">best</span>' if passed == best and best > 0 else ""
            cells.append(f'<td>{"<b>" if passed == best else ""}'
                         f'<a href="#line-{line["id"]}">{passed} / {total}</a>'
                         f'{"</b>" if passed == best else ""}{mark}</td>')
        rows.append(
            f'<tr><th scope="row"><a href="#line-{line["id"]}">'
            f'{shown(LINE_LABEL.get(line["id"], line["title"]))}</a></th>'
            + "".join(cells) + '</tr>'
        )
    best_total = max(totals[k]["passed"] for k in KERNEL_ORDER)
    total_cells = []
    for k in KERNEL_ORDER:
        passed = totals[k]["passed"]
        mark = '<span class="best-mark">best</span>' if passed == best_total else ""
        total_cells.append(f'<td>{"<b>" if passed == best_total else ""}'
                           f'<a href="#cases">{passed} / {total_cases}</a>'
                           f'{"</b>" if passed == best_total else ""}{mark}</td>')
    cap_table = (
        '<div class="table-wrap"><table class="ev__table ev__table--num compare__table">'
        '<thead><tr><th scope="col">Task</th><th scope="col">Catallax '
        f'{escape(labels["catallax"])}</th><th scope="col">OpenCASCADE {escape(labels["occt"])}</th>'
        f'<th scope="col">SolidCraft {escape(labels["solidcraft"])}</th></tr></thead>'
        f'<tbody>{"".join(rows)}'
        f'<tr class="compare__total"><th scope="row">All cases</th>{"".join(total_cells)}</tr>'
        '</tbody></table></div>'
    )

    # Opening bars
    op = data["opening"]["kernels"]
    max_med = max((op[k]["median_s"] or 0) for k in KERNEL_ORDER) or 1.0
    max_p90 = max((op[k]["p90_s"] or 0) for k in KERNEL_ORDER) or 1.0
    op_rows = []
    for k in KERNEL_ORDER:
        o = op[k]
        op_rows.append(
            f'<tr><th scope="row">{escape(KERNEL_NAMES[k])}</th>'
            f'<td>{o["opened"]} / {data["opening"]["files"]}'
            f'<small>{o["timeouts"]} timeout, {o["failed"]} failed</small></td>'
            f'<td class="k-{k}">{bar(o["median_s"], max_med, "s")}</td>'
            f'<td class="k-{k}">{bar(o["p90_s"], max_p90, "s")}</td></tr>'
        )
    opening_table = (
        '<div class="table-wrap"><table class="ev__table ev__table--num timing">'
        '<thead><tr><th scope="col">Kernel</th><th scope="col">Opened, 30 s limit</th>'
        '<th scope="col">Median time</th><th scope="col">Slowest tenth (90th percentile)</th>'
        '</tr></thead><tbody>' + "".join(op_rows) + '</tbody></table></div>'
    )

    # Ordinary job bars
    job_rows = []
    for job in data["timing"]["jobs"]:
        vals = {k: job["kernels"].get(k, {}).get("median_ms") for k in KERNEL_ORDER}
        finite = [v for v in vals.values() if v is not None and v > 0]
        scale = max(finite) if finite else 1.0
        job_rows.append(
            f'<tr><th scope="row">{shown(job["title"])}</th>'
            + "".join(f'<td class="k-{k}">{bar(vals[k], scale, "ms")}</td>' for k in KERNEL_ORDER)
            + '</tr>'
        )
    jobs_table = (
        '<div class="table-wrap"><table class="ev__table ev__table--num timing">'
        f'<thead><tr><th scope="col">Ordinary job</th><th scope="col">Catallax {escape(labels["catallax"])}</th>'
        f'<th scope="col">OpenCASCADE {escape(labels["occt"])}</th>'
        f'<th scope="col">SolidCraft {escape(labels["solidcraft"])}</th></tr></thead>'
        '<tbody>' + "".join(job_rows) + '</tbody></table></div>'
    )

    # SolidDraft steps
    sd_rows = []
    sd_max = max((step["median_ms"] or 0) for step in data["soliddraft"]["steps"]) or 1.0
    for step in data["soliddraft"]["steps"]:
        sd_rows.append(
            f'<tr><th scope="row">{shown(step["name"])}</th>'
            f'<td>{bar(step["median_ms"], sd_max, "ms")}</td></tr>'
        )
    sd_table = (
        '<div class="table-wrap"><table class="ev__table ev__table--num timing">'
        '<thead><tr><th scope="col">Whole step in SolidDraft v0.11.2</th>'
        '<th scope="col">Median time</th></tr></thead><tbody>' + "".join(sd_rows) + '</tbody></table></div>'
    )

    # Cases behind a click
    detail_blocks = []
    for line in data["lines"]:
        case_rows = []
        for case in line["cases"]:
            cells = []
            for kernel in KERNEL_ORDER:
                item = case["kernels"].get(kernel, {})
                outcome = item.get("outcome", "missing")
                cls = "yes" if item.get("pass") else "no"
                detail = item.get("detail") or ""
                title = f' title="{escape(detail)}"' if detail else ""
                cells.append(f'<td class="{cls}"{title}>{escape(outcome)}</td>')
            case_rows.append(
                f'<tr><th scope="row">{shown(case["title"])}</th>'
                f'<td><small>{shown(case["method"])}; tolerance {escape(str(case["tol_rel"]))} relative'
                f'{", " + escape(str(case["tol_abs"])) + " absolute" if case["tol_abs"] else ""}</small></td>'
                + "".join(cells) + "</tr>"
            )
        detail_blocks.append(
            f'<details id="line-{line["id"]}"><summary>{shown(LINE_LABEL.get(line["id"], line["title"]))} '
            f'— Catallax {line["counts"]["catallax"]["passed"]} of {line["counts"]["catallax"]["total"]}, '
            f'OpenCASCADE {line["counts"]["occt"]["passed"]} of {line["counts"]["occt"]["total"]}, '
            f'SolidCraft {line["counts"]["solidcraft"]["passed"]} of {line["counts"]["solidcraft"]["total"]}</summary>'
            '<div class="table-wrap"><table class="ev__table"><thead><tr><th scope="col">Case</th>'
            '<th scope="col">Outside check</th><th scope="col">Catallax</th>'
            '<th scope="col">OpenCASCADE</th><th scope="col">SolidCraft</th></tr></thead>'
            f'<tbody>{"".join(case_rows)}</tbody></table></div></details>'
        )

    versions_rows = "".join(
        f'<tr><th scope="row">{escape(KERNEL_NAMES[k])}</th>'
        f'<td>{escape(KERNEL_NAMES[k])}</td>'
        f'<td>{escape({"catallax": "release-candidate build", "occt": "cadquery-ocp bindings", "solidcraft": "published command-line release"}[k])}</td></tr>'
        for k in KERNEL_ORDER
    ) + (
        '<tr><th scope="row">SolidDraft v0.11.2</th><td>SolidDraft v0.11.2</td>'
        '<td>desktop application driven over its local MCP server</td></tr>'
    )

    # Failure summary bullet
    def failures(kernel):
        out = []
        for line in data["lines"]:
            for case in line["cases"]:
                item = case["kernels"].get(kernel, {})
                if not item.get("pass"):
                    out.append(f'{case["id"]}: {item.get("outcome", "failed")}')
        return out

    fail_text = []
    for k in KERNEL_ORDER:
        bad = failures(k)
        if not bad:
            fail_text.append(f'{KERNEL_SHORT[k]} passed every case.')
        else:
            sample = "; ".join(bad[:6])
            more = f"; and {len(bad) - 6} more" if len(bad) > 6 else ""
            fail_text.append(f'{KERNEL_SHORT[k]} failed {len(bad)} case{"s" if len(bad) != 1 else ""}: {sample}{more}.')

    caveats = [
        f'Catallax {escape(labels["catallax"])} is a release-candidate build measured before the release tag; '
        f'the numbers are rerun on the release tag before publication.',
    ]
    if data["labels"].get("timings_note"):
        caveats.append(escape(data["labels"]["timings_note"]))
    caveats += [
        'Public-part picks were fixed before any kernel ran: the first 20 valid single solids meeting the '
        'operation precondition in byte-size order from the 300-file public selection, the same files for '
        'every kernel. Formulas and reference lengths for those cases are computed from the input geometry, '
        'never from a kernel answer. Public parts are opened within each program\'s tolerance before every '
        'operation. Mirroring uses a flat face of the part as its plane and expects twice the input volume; '
        'one solid or two touching valid solids are accepted. Hollowing accepts one valid solid, or two valid '
        'solids where the proof shows the opened face is the only join between two skins. Where the proof shows '
        'the wall or the round cannot fit, refusal is the expected answer and an answer is rejected. Drawings '
        'are compared with the filled mesh of the input: on an 800 px sheet every visible-outline pixel must '
        'lie within 2 px of a drawn visible line and every drawn line must stay within 2 px of the filled '
        'shape, with no gap and with hidden lines present. The same rules apply to all three programs.',
        'Chosen harder shapes are fixed cases too: three radii at one corner, hollowing a rounded part, '
        'taper after a round, a freeform body with a hole and a round, and a spring through a plate.',
        'Hollowing and the harder shapes without a closed-form volume are checked by a valid solid (one, or '
        'two where the case proof allows), fixed volume bounds or second-program reading, and the case list '
        'states which check applied.',
        f'Failures: {" ".join(fail_text)}',
        'Every value on this page comes from the committed results; the bound method note and raw '
        'measurements are linked below. Cases are a fixed sample, not a full feature matrix or a proof '
        'for all inputs.',
        'Timings are one machine and one pinned core, not a general speed ranking. Opening coverage is '
        'reported with timeouts and failures so a missing file cannot hide behind a median. Process start '
        'is excluded from internal open time and kept in raw wall times.',
    ]
    caveat_html = "".join(f"<li>{item}</li>" for item in caveats)

    method_html = (
        f'<div class="table-wrap"><table class="ev__table">'
        '<thead><tr><th scope="col">Program</th><th scope="col">Version</th>'
        '<th scope="col">How it ran</th></tr></thead>'
        f'<tbody>{versions_rows}</tbody></table></div>'
        f'<p><b>Machine.</b> {escape(machine["description"])}; {escape(str(machine.get("cpu") or ""))}; '
        f'{escape(str(machine.get("cpus") or ""))} logical CPUs. Core {escape(str(machine.get("core")))} pinned '
        f'with taskset; one-minute load average {load1(machine.get("loadavg_start"))} at start and '
        f'{load1(machine.get("loadavg_end"))} after opening. One thread per program where it exposes the choice.</p>'
        f'<p><b>Capability cases.</b> {total_cases} cases: 65 base cases, 220 public-part cases '
        f'(20 picks for each of 11 operations) and five harder shapes. Each case carries its outside check '
        f'fixed with the case: a closed-form volume, a stored reference, a section length, a drawing outline '
        f'compared with the filled mesh within 2 px with no gap, a weight error interval containing the '
        f'formula, or a valid STEP opened by an outside program. Public parts are opened within each '
        f'program\'s tolerance before every operation. A mirror about a flat face of the part may end as one '
        f'solid or two touching solids, with twice the input volume. Hollowing accepts one or two valid solids '
        f'where the proof shows the opened face splits two skins; where the proof shows a 1 mm wall or round '
        f'cannot fit, refusal is the expected answer. OpenCASCADE reads exported STEP and IGES; Catallax is a '
        f'second reader for SolidCraft where a reader and the formula disagree.</p>'
        f'<p><b>Opening.</b> 300 public STEP files, every tenth file of the P1 selection sorted by size, '
        f'each pinned by SHA-256 in the raw data. The same 30 s wall limit applies to every program. '
        f'The displayed time is each program\'s internal open time; process start is excluded and recorded '
        f'as wall time in raw data. Median and 90th percentile use files opened within the limit; timeouts '
        f'and failures are listed separately.</p>'
        f'<p><b>Jobs.</b> Ten jobs with {data["timing"]["repeats"]} measured runs after one warm-up job per '
        f'program, tools used in the same order. Save jobs include building the part and writing the file. '
        f'Catallax and OpenCASCADE rebuild the edited 20-step part; SolidCraft uses its native parameter '
        f'change. Measurement and inspection calls are excluded from build timers.</p>'
        f'<p><b>SolidDraft.</b> Rows are MCP round-trip wall times of whole person steps on three fresh '
        f'application runs under a virtual display; they are not kernel measurements and are not mixed into '
        f'the job bars.</p>'
        f'<p class="mono ev__tags"><a href="{RAW_BLOB}v0.9.0-comparison.md">Method and notes</a> · '
        f'<a href="{RAW_BLOB}v0.9.0-comparison.json">Raw measurements</a> · '
        f'<a href="compare-results.json">Committed results</a></p>'
    )

    older = (
        '<p>Earlier comparisons are kept on dated pages: '
        '<a href="compare-2026-11.html">November 2026 three-kernel run</a>, '
        '<a href="comparison-2026-12.html">December 2026 five-tool target comparison</a>, '
        '<a href="comparison-2026-10.html">October 2026 five-tool target comparison</a>.</p>'
    )

    body = f'''
<main id="main" class="read ev compare-page">
  <header class="compare__head">
    <p class="ev__lede">{sentence}</p>
  </header>

  <section id="capability" aria-labelledby="capability-h">
    <h1 class="ev__h" id="capability-h">What each one can do</h1>
    <p class="compare__note">Cases passed of cases tried, by task. The best result on each line is marked <span class="best-mark">best</span>. Click a task for its single cases.</p>
    {cap_table}
  </section>

  <section id="speed" aria-labelledby="speed-h">
    <h2 class="ev__h" id="speed-h">How long it takes</h2>
    <h3>Opening 300 public STEP files</h3>
    <p class="compare__note">Same files, same 30 s limit, one pinned core. Bars are time; shorter is less wait. The time is the program's internal open time, not process start.</p>
    {opening_table}
    <h3>Ten ordinary jobs</h3>
    <p class="compare__note">Median of {data["timing"]["repeats"]} measured runs after one warm-up job per program; bars are relative within each job row. Save jobs include building and writing the file. The last job changes one width early in a 20-step part.</p>
    {jobs_table}
    <h3>SolidDraft whole steps</h3>
    <p class="compare__note">Round-trip time for whole person steps in the desktop application over its local MCP server; not part of the kernel bars.</p>
    {sd_table}
  </section>

  <section id="cases" aria-labelledby="cases-h">
    <h2 class="ev__h" id="cases-h">The single cases</h2>
    <p class="mono ev__tags">Click a task to see every case, its outside check and each program's outcome. Full details are in <a href="{RAW_BLOB}v0.9.0-comparison.md">method and notes</a> and <a href="{RAW_BLOB}v0.9.0-comparison.json">raw measurements</a>.</p>
    {''.join(detail_blocks)}
  </section>

  <section id="method" aria-labelledby="method-h">
    <h2 class="ev__h" id="method-h">How it was measured and versions</h2>
    {method_html}
    <h3>What this run does not claim</h3>
    <ul class="ev__list">{caveat_html}</ul>
    <h3>Earlier comparisons</h3>
    {older}
  </section>
</main>
'''
    source = ("Method and raw data", RAW_BLOB + "v0.9.0-comparison.md", "v0.9.0 comparison")
    return pages.chrome("Compare", "Catallax, OpenCASCADE and SolidCraft on the same fixed capability cases, ordinary jobs, public STEP files and SolidDraft steps.", "compare.html", 0, "compare.html", body, source)


def index_section(data):
    totals = data["totals"]
    opening = data["opening"]["kernels"]
    max_open = max((opening[k]["median_s"] or 0) for k in KERNEL_ORDER) or 1.0
    rows = []
    for kernel in KERNEL_ORDER:
        passed = totals[kernel]["passed"]
        total = totals[kernel]["total"]
        median = opening[kernel]["median_s"]
        ratio_cap = max(0.02, passed / total)
        ratio_open = max(0.02, min(1.0, (median or 0) / max_open)) if median is not None else 0.02
        highlight = ' class="is-us"' if kernel == "catallax" else ""
        rows.append(
            f'        <tr{highlight} role="row"><th scope="row" role="rowheader">{escape(KERNEL_NAMES[kernel])}</th>'
            f'<td role="cell" style="--v:{ratio_cap:.3f}"><i></i><b>{passed} / {total}</b></td>'
            f'<td role="cell" style="--v:{ratio_open:.3f}"><i></i><b>{fmt_s(median)} s</b></td></tr>'
        )
    return (
        '  <figure class="chart" id="comparison-summary">\n'
        '    <table role="table">\n'
        f'      <caption class="sr">Capability cases passed out of {totals["catallax"]["total"]} and median open time on 300 public STEP files, by kernel</caption>\n'
        '      <thead class="sr" role="rowgroup"><tr role="row"><th scope="col" role="columnheader">Kernel</th>'
        '<th scope="col" role="columnheader">Capability cases</th><th scope="col" role="columnheader">Median open time</th></tr></thead>\n'
        '      <tbody role="rowgroup">\n' + "\n".join(rows) + '\n      </tbody>\n'
        '    </table>\n'
        '    <figcaption class="mono"><span class="key key--a">Cases</span><span class="key key--b">Open</span>'
        f'<span>Capability cases passed, of {totals["catallax"]["total"]}, and median time to open 300 public STEP files; Catallax {escape(data["labels"]["catallax"])}</span>'
        '<span class="truth">Finishing or refusing is not a correctness claim.</span>'
        '<a href="compare.html">Full comparison</a></figcaption>\n'
        '  </figure>'
    )


def render_index(data, text):
    section = index_section(data)
    new_text, count = re.subn(r'  <figure class="chart" id="comparison-summary">.*?</figure>',
                              lambda _: section, text, flags=re.DOTALL)
    if count != 1:
        raise SystemExit("index.html must have exactly one comparison-summary figure")
    tile = r'(<li><a href="compare\.html"><b>Compare</b><span>)(.*?)(</span>)'
    new_text, tile_count = re.subn(
        tile,
        lambda m: m.group(1) + "Catallax 0.9.0, OpenCASCADE 8.0.1.2.0 and SolidCraft v0.79.0 on fixed capability cases, timing and public STEP files." + m.group(3),
        new_text, count=1)
    if tile_count != 1:
        raise SystemExit("index.html Compare tile not found")
    return new_text


def render_bench_section(data):
    totals = data["totals"]
    opening = data["opening"]["kernels"]
    return (
        '<section class="sheet bench" id="bench">\n'
        '  <h2>\n'
        '    <span class="ln"><span>The kernel <em>comparison</em>.</span></span>\n'
        '  </h2>\n'
        f'  <p class="checkpoint__lede">This run measured Catallax 0.9.0 against OpenCASCADE 8.0.1.2.0 and SolidCraft v0.79.0 '
        f'on {totals["catallax"]["total"]} fixed capability cases, ten ordinary jobs and 300 public STEP files. '
        f'Capability counts cases whose answer passed an outside check fixed before the run. '
        f'<a href="compare.html">Full comparison</a>.</p>\n'
        + "  " + index_section(data).replace("\n", "\n  ") + "\n"
        '</section>'
    )


def apply_index(data, text):
    new_text = render_index(data, text)
    # Replace the old five-tool bench section as well, when it is still present.
    if 'id="bench"' in new_text:
        section = render_bench_section(data)
        new_text, count = re.subn(r'<section class="sheet bench" id="bench">.*?</section>',
                                  lambda _: section, new_text, flags=re.DOTALL)
        if count != 1:
            raise SystemExit("index.html bench section could not be replaced")
    return new_text


def write_our_failures(data):
    out_dir = ROOT / "data" / "cx-kernel-site-comparison"
    out_dir.mkdir(parents=True, exist_ok=True)
    lines = [
        "# Catallax failures",
        "",
        "One line per failing case, with its input file where there is one, and the cause in plain words; these are to be cured before the release.",
        "",
    ]
    count = 0
    for line in data["lines"]:
        for case in line["cases"]:
            item = case.get("kernels", {}).get("catallax", {})
            if item.get("pass"):
                continue
            kind = case.get("kind", "")
            model = case.get("model_id", "")
            if kind == "public_op" and model:
                where = f" ({model}.step)"
            elif kind.startswith("hard_"):
                where = " (hard shape)"
            else:
                where = ""
            cause = (item.get("cause") or item.get("outcome") or "failed").replace("\n", " ").strip()
            lines.append(f"- `{case['id']}`{where}: {cause}")
            count += 1
    if count == 0:
        lines.append("- None: every case passed for Catallax.")
    (out_dir / "our-failures.md").write_text("\n".join(lines) + "\n")


def write_evidence(data, raw_path):
    lines = []
    labels = data["labels"]
    totals = data["totals"]
    total_cases = totals["catallax"]["total"]
    lines.append("# Kernel comparison, Catallax 0.9.0 (pre-release)\n")
    lines.append(f"Measured {data['measured_on']} on {data['machine']['description']} "
                 f"({data['machine'].get('cpu') or ''}), one pinned core, no other jobs. "
                 "Catallax 0.9.0 is the upcoming release built from main at "
                 f"`{labels['catallax_revision']}`; Cargo still reports 0.8.0.")
    if labels.get("timings_note"):
        rev = labels.get("timings_revision")
        lines[-1] += (f" {labels['timings_note']}"
                      + (f" (timing build `{rev}`)." if rev else ""))
    else:
        lines.append(lines.pop() + " This note and the site page are held in a draft until the "
                     "measurement reruns on the release tag.\n")
    lines.append("## Versions\n")
    lines.append("| Kernel | Version | Revision or build |")
    lines.append("|---|---|---|")
    lines.append(f"| Catallax | 0.9.0 (pre-release) | `{labels['catallax_revision']}` |")
    lines.append(f"| OpenCASCADE | {labels['occt']} | cadquery-ocp {labels['occt']} (OCP Python bindings) |")
    lines.append(f"| SolidCraft | {labels['solidcraft']} | published Linux x86_64 release archive |")
    lines.append(f"| SolidDraft | {labels['soliddraft']} | published Linux x86_64 release tarball, app under xvfb |")
    lines.append("\n## Capability cases\n")
    lines.append(f"{total_cases} fixed cases declared before the run: 65 base cases on the 13 lines "
                 "(five each, six for lofts and sweeps), 220 public-part cases (20 picks for each of 11 "
                 "operations) and five harder own shapes. Public picks were fixed before any kernel ran: "
                 "from the 300-file public selection sorted by size (then model id), the first 20 valid "
                 "single solids meeting each operation's geometric precondition, the same files for every "
                 "kernel; `tools/kernel-site/public-picks.json` records them and the independent proofs for "
                 "corrected cases. A case counts when the kernel's answer passes the outside check recorded "
                 "with that case: formula volume difference, stored reference, section length, drawing outline "
                 "against the filled mesh, stated error interval, or valid STEP opened by an outside program; "
                 "where the proof shows a 1 mm wall or round cannot fit, a refusal is the required answer and "
                 "an answer is rejected. OpenCASCADE reads exported STEP and IGES. "
                 "For SolidCraft, Catallax is a second outside reader where OpenCASCADE and the formula "
                 "differ.\n")
    lines.append("| Line | Catallax 0.9.0 | OpenCASCADE 8.0.1.2.0 | SolidCraft v0.79.0 |")
    lines.append("|---|---|---|---|")
    for line in data["lines"]:
        c = line["counts"]
        lines.append(f"| {line['title']} | {c['catallax']['passed']} / {c['catallax']['total']} | "
                     f"{c['occt']['passed']} / {c['occt']['total']} | "
                     f"{c['solidcraft']['passed']} / {c['solidcraft']['total']} |")
    lines.append(f"| All lines | {totals['catallax']['passed']} / {total_cases} | "
                 f"{totals['occt']['passed']} / {total_cases} | "
                 f"{totals['solidcraft']['passed']} / {total_cases} |")
    proof_lines = []
    for line in data["lines"]:
        for case in line["cases"]:
            texts = []
            for key in ("proof", "base_volume_proof"):
                proof = case.get(key)
                if isinstance(proof, dict):
                    conclusion = proof.get("conclusion")
                    if conclusion and conclusion not in texts:
                        texts.append(conclusion)
            if texts:
                proof_lines.append(f"- `{case['id']}`: " + " ".join(texts))
    if proof_lines:
        lines.append("\n### Proofs beside corrected cases\n")
        lines.append("Independent readings from pure STEP topology and non-kernel quadrature; the same proof "
                     "applies to every kernel. Full numerical facts are in the raw file and in "
                     "`tools/kernel-site/proofs.py`.\n")
        lines.extend(proof_lines)
    lines.append("\n### Failed cases and reasons\n")
    lines.append("| Case | Kernel | Reason |")
    lines.append("|---|---|---|")
    for line in data["lines"]:
        for case in line["cases"]:
            for kernel in KERNEL_ORDER:
                item = case["kernels"].get(kernel, {})
                if not item.get("pass"):
                    reason = item.get("outcome") or "failed"
                    detail = (item.get("detail") or "").replace("|", "\\|").replace("\n", " ")
                    reason_text = reason + (f" ({detail})" if detail and detail != reason else "")
                    lines.append(f"| {case['id']} | {KERNEL_SHORT[kernel]} | {reason_text} |")
    lines.append("\n## Opening 300 public STEP files\n")
    lines.append("300 files, every tenth file of the P1 3,000-file selection sorted by size, SHA-256 pinned in "
                 "the raw data. Same 30 s limit for every kernel; one pinned core. Times are each tool's "
                 "internal open time; process start is excluded and kept as wall time. Median and 90th "
                 "percentile use files opened within the limit; timeouts and failures are counted separately. "
                 "A profile of ten files and what Catallax does in the time is in "
                 "`data/cx-kernel-site-comparison/opening-time.md`.\n")
    lines.append("| Kernel | Opened | Timeouts | Other failures | Median | 90th percentile | Slowest |")
    lines.append("|---|---|---|---|---|---|---|")
    for kernel in KERNEL_ORDER:
        o = data["opening"]["kernels"][kernel]
        lines.append(f"| {KERNEL_NAMES[kernel]} | {o['opened']} / {data['opening']['files']} | {o['timeouts']} | "
                     f"{o['failed']} | {fmt_s(o['median_s'])} s | {fmt_s(o['p90_s'])} s | {fmt_s(o['max_s'])} s |")
    lines.append("\n## Ordinary jobs\n")
    lines.append(f"Median of {data['timing']['repeats']} measured runs after one warm-up job per kernel; tools "
                 "used in the same order. Save jobs include building and writing the file. Catallax and "
                 "OpenCASCADE rebuild the 20-step part for the last job; SolidCraft uses its native parameter "
                 "change. Inspection and measurement calls are excluded.\n")
    lines.append("| Job | Catallax 0.9.0 | OpenCASCADE 8.0.1.2.0 | SolidCraft v0.79.0 |")
    lines.append("|---|---|---|---|")
    for job in data["timing"]["jobs"]:
        vals = [fmt_ms(job["kernels"].get(k, {}).get("median_ms")) for k in KERNEL_ORDER]
        lines.append(f"| {job['title']} | {vals[0]} | {vals[1]} | {vals[2]} |")
    lines.append("\n## SolidDraft v0.11.2 whole steps\n")
    lines.append("Client round-trip wall time over the local MCP server; the application ran under xvfb on the "
                 "same machine, three fresh runs. Not part of the kernel bars.\n")
    lines.append("| Step | Median | Three runs |")
    lines.append("|---|---|---|")
    for step in data["soliddraft"]["steps"]:
        samples = ", ".join(fmt_ms(v) for v in step["samples_ms"])
        lines.append(f"| {step['name']} | {fmt_ms(step['median_ms'])} | {samples} |")
    lines.append("\n## Caveats\n")
    def failed_summary(kernel):
        parts = []
        for line in data["lines"]:
            bad = [c for c in line["cases"] if not c["kernels"].get(kernel, {}).get("pass")]
            if bad:
                outcomes = sorted({c["kernels"][kernel]["outcome"] for c in bad})
                parts.append(f"{LINE_LABEL.get(line['id'], line['title'])} ({len(bad)}: {', '.join(outcomes)})")
        return "; ".join(parts)
    lines.append(f"- Catallax 0.9.0 passed {totals['catallax']['passed']} of {total_cases}. "
                 f"Failing new cases for Catallax are listed with their files in "
                 f"`data/cx-kernel-site-comparison/our-failures.md`. Lines with failures: "
                 + (failed_summary("catallax") or "none") + ".")
    lines.append(f"- OpenCASCADE {labels['occt']} passed {totals['occt']['passed']} of {total_cases}. "
                 "Lines with failures: " + (failed_summary("occt") or "none") + ".")
    lines.append(f"- SolidCraft {labels['solidcraft']} passed {totals['solidcraft']['passed']} of {total_cases}. "
                 "Lines with failures: " + (failed_summary("solidcraft") or "none") + ".")
    lines.append("- Public-part cases judge the same fixed 20 picks per operation; a public part that a "
                 "program cannot import or operate on counts as a failure for that program. Public parts are "
                 "opened within each program's tolerance before every operation. Mirroring uses a flat face "
                 "of the part as its plane and expects twice the input volume; one solid or two touching valid solids "
                 "are accepted. Drawings are compared with the filled mesh on an 800 px sheet: every "
                 "visible-outline pixel must be within 2 px of a drawn visible line, every drawn line must "
                 "stay within 2 px of the filled shape, with no gap and with hidden lines present. The same "
                 "rules apply to all three programs.")
    lines.append("- Hollow outer bounds use tight geometric bounds, not loose surface-control boxes; on the "
                 "flagged public hollows every program that returned a solid kept the input bounds. "
                 "OpenCASCADE's pub-hollow-00001235 output is a shell (no solid) and its pub-hollow-00000159 "
                 "output is unchanged from the input. Catallax's two 1 mm hollows refuse because the part is "
                 "only 0.63 mm and 0.87 mm thick at its deepest point; SolidCraft refuses the same two.")
    lines.append("- Cases are a fixed sample of 13 lines and 11 public operations, not a complete feature matrix.")
    lines.append("- Timings are one machine and one pinned core, not a general speed ranking.")
    lines.append("\n## Raw data and rerun\n")
    lines.append(f"Raw measurements: [`{raw_path.relative_to(ROOT)}`]({raw_path.name}). "
                 "The comparison page is `site/compare.html`; the committed projection is "
                 "`site/compare-results.json`. On the release tag, rerun the measurement and renderer with "
                 "one command using `tools/kernel-site/run_release.py` (see `tools/kernel-site/README.md`).")
    NOTE_PATH.parent.mkdir(parents=True, exist_ok=True)
    NOTE_PATH.write_text("\n".join(lines) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--import-run", type=Path)
    parser.add_argument("--soliddraft", type=Path)
    parser.add_argument("--measured-on", default="1 January 2027")
    parser.add_argument("--machine", default="Oracle Cloud worker, 36 OCPU")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if args.check:
        data = json.loads(DATA_PATH.read_text())
        page = render_page(data)
        if PAGE_PATH.read_text() != page:
            raise SystemExit("compare.html is stale; run site/render/compare.py --import-run ...")
        index = apply_index(data, INDEX_PATH.read_text())
        if index != INDEX_PATH.read_text():
            raise SystemExit("index.html comparison summary is stale; run site/render/compare.py --import-run ...")
        print("compare.html and index.html match compare-results.json")
        return
    if not args.import_run:
        parser.error("give --import-run RAW_DIR or --check")
    if not args.soliddraft:
        parser.error("--soliddraft JSON is required with --import-run")
    raw_dir = args.import_run
    meta = json.loads((Path(raw_dir) / "run-meta.json").read_text())
    labels = meta.get("labels", {})
    data, public_raw = load_raw(raw_dir, args.soliddraft, labels, args.measured_on, args.machine)
    DATA_PATH.write_text(json.dumps(data, indent=1) + "\n")
    RAW_PATH.parent.mkdir(parents=True, exist_ok=True)
    RAW_PATH.write_text(json.dumps(public_raw, indent=1) + "\n")
    write_evidence(data, RAW_PATH)
    write_our_failures(data)
    PAGE_PATH.write_text(render_page(data))
    INDEX_PATH.write_text(apply_index(data, INDEX_PATH.read_text()))
    print("wrote compare-results.json, compare.html, index.html, raw evidence and note")


if __name__ == "__main__":
    main()
