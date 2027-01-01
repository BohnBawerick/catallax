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


def short_outcome(check, result):
    if check.get("pass"):
        if "second program" in (check.get("reason") or ""):
            return "yes*"
        return "yes"
    status = result.get("status")
    reason = check.get("reason") or ""
    detail = str(check.get("detail") or result.get("error") or result.get("reason") or "")
    if status == "not_expressible":
        return "not expressible"
    if status == "failed":
        low = detail.lower()
        if "fillet not done" in low:
            return "fillet failed"
        if "smlib" in low:
            return "loose input refused"
        return "operation failed"
    if reason == "no stated error bound":
        return "no stated error bound"
    if reason == "no IGES exported":
        return "no IGES written"
    if reason == "IGES volume differs":
        return "IGES volume differs"
    if reason == "outside volume differs":
        return "volume differs"
    if reason == "STEP invalid or not one solid":
        return "STEP invalid"
    if reason == "no status":
        return "no answer"
    if status == "refused":
        return "refused"
    if status == "timeout":
        return "timeout"
    return reason or status or "failed"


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
                "method": case["truth"]["method"],
                "expected": case["expected"],
                "tol_rel": case["truth"]["tol_rel"],
                "tol_abs": case["truth"]["tol_abs"],
                "kernels": {},
            }
            for kernel in KERNEL_ORDER:
                item = cap.get(case["id"] + "/" + kernel)
                if not item:
                    continue
                result = item["result"]
                check = item["check"]
                outcome = short_outcome(check, result)
                passed = bool(check.get("pass"))
                case_record["kernels"][kernel] = {
                    "pass": passed,
                    "outcome": outcome,
                    "reason": check.get("reason"),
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


def render_page(data):
    labels = data["labels"]
    totals = data["totals"]
    machine = data["machine"]
    cat = labels
    head_html = pages.heading(["Kernel <em>comparison</em>."])
    pinned = "" if "pinned" in machine["description"].lower() else ", one pinned core"
    lede = (
        f'Catallax {escape(cat["catallax"])} at <code>{escape(cat["catallax_revision"][:12])}</code>, '
        f'OpenCASCADE {escape(cat["occt"])} and SolidCraft {escape(cat["solidcraft"])} ran the same '
        f'{totals["catallax"]["total"]} fixed capability cases, ten ordinary jobs and 300 public STEP files. '
        f'Measured on {escape(data["measured_on"])} on {escape(machine["description"])}{pinned}; no other jobs.'
    )
    status = (
        f'<div class="scope"><p><b>Draft until the release tag.</b> Catallax {escape(cat["catallax"])} is the '
        f'upcoming release built from main at <code>{escape(cat["catallax_revision"][:12])}</code>; Cargo still '
        f'reports 0.8.0. These numbers are held in a draft pull request and rerun from the release tag with one '
        f'command before publication. {method_link("Method, versions and raw data")}.</p></div>'
    )

    # Capability table
    rows = []
    for line in data["lines"]:
        cells = "".join(
            f'<td>{link(f"{line["counts"][k]["passed"]} / {line["counts"][k]["total"]}", "#line-" + line["id"])}</td>'
            for k in KERNEL_ORDER
        )
        rows.append(f'<tr><th scope="row">{link(escape(line["title"]), "#line-" + line["id"])}</th>{cells}</tr>')
    total_cells = "".join(
        f'<td>{link(f"{totals[k]["passed"]} / {totals[k]["total"]}", "#lines")}</td>'
        for k in KERNEL_ORDER
    )
    cap_table = (
        '<div class="table-wrap"><table class="ev__table ev__table--num">'
        '<thead><tr><th scope="col">Line</th><th scope="col">Catallax 0.9.0</th>'
        '<th scope="col">OpenCASCADE 8.0.1.2.0</th><th scope="col">SolidCraft v0.79.0</th></tr></thead>'
        f'<tbody>{"".join(rows)}<tr><th scope="row">All lines</th>{total_cells}</tr></tbody></table></div>'
    )
    cap_lede = (
        f'Each line has five fixed cases (six for lofts and sweeps), declared in '
        f'<code>tools/kernel-site/cases.py</code> before the run. A case counts only when the kernel answers '
        f'and the answer passes an outside check fixed with the case: a closed-form volume, a stored '
        f'reference, a section or drawing length, or a stated error interval that contains the formula. '
        f'OpenCASCADE reads every exported STEP and IGES; for SolidCraft, Catallax is a second outside '
        f'reader when OpenCASCADE and the formula disagree. Cases whose answer is a different shape or '
        f'cannot be expressed by the tool fail; the case table below states why.'
    )

    # Line details
    detail_blocks = []
    for line in data["lines"]:
        case_rows = []
        for case in line["cases"]:
            cells = []
            for kernel in KERNEL_ORDER:
                outcome = case["kernels"].get(kernel, {}).get("outcome", "missing")
                passed = case["kernels"].get(kernel, {}).get("pass", False)
                cls = "yes" if passed else "no"
                detail = case["kernels"].get(kernel, {}).get("detail") or ""
                title = f' title="{escape(detail)}"' if detail else ""
                cells.append(f'<td class="{cls}"{title}>{escape(outcome)}</td>')
            case_rows.append(
                f'<tr><th scope="row">{escape(case["title"])}</th>'
                f'<td><small>{escape(case["method"])}; tolerance {escape(str(case["tol_rel"]))} relative'
                f'{", " + escape(str(case["tol_abs"])) + " absolute" if case["tol_abs"] else ""}</small></td>'
                + "".join(cells) + "</tr>"
            )
        detail_blocks.append(
            f'<details id="line-{line["id"]}"><summary>{escape(line["title"])} '
            f'({line["counts"]["catallax"]["passed"]} / {line["counts"]["catallax"]["total"]} Catallax, '
            f'{line["counts"]["occt"]["passed"]} / {line["counts"]["occt"]["total"]} OpenCASCADE, '
            f'{line["counts"]["solidcraft"]["passed"]} / {line["counts"]["solidcraft"]["total"]} SolidCraft)</summary>'
            '<div class="table-wrap"><table class="ev__table"><thead><tr><th scope="col">Case</th>'
            '<th scope="col">Outside check</th><th scope="col">Catallax</th>'
            '<th scope="col">OpenCASCADE</th><th scope="col">SolidCraft</th></tr></thead>'
            f'<tbody>{"".join(case_rows)}</tbody></table></div>'
            f'<p class="mono ev__tags">Case list and checks: {raw_link("raw data", "#capability")} · '
            f'{method_link("method", "#capability")}.</p></details>'
        )

    # Opening table
    opening_rows = []
    for kernel in KERNEL_ORDER:
        o = data["opening"]["kernels"][kernel]
        opening_rows.append(
            f'<tr class="k-{kernel}"><th scope="row">{escape(KERNEL_NAMES[kernel])}</th>'
            f'<td>{o["opened"]} / {data["opening"]["files"]}</td>'
            f'<td>{o["timeouts"]}</td><td>{o["failed"]}</td>'
            f'<td>{fmt_s(o["median_s"])} s</td><td>{fmt_s(o["p90_s"])} s</td>'
            f'<td>{fmt_s(o["max_s"])} s</td></tr>'
        )
    opening_table = (
        '<div class="table-wrap"><table class="ev__table ev__table--num">'
        '<thead><tr><th scope="col">Kernel</th><th scope="col">Opened</th><th scope="col">Timeouts at 30 s</th>'
        '<th scope="col">Other failures</th><th scope="col">Median</th><th scope="col">90th percentile (slowest tenth)</th>'
        '<th scope="col">Slowest</th></tr></thead><tbody>' + "".join(opening_rows) + '</tbody></table></div>'
    )

    # Ordinary jobs
    job_rows = []
    for job in data["timing"]["jobs"]:
        values = {k: job["kernels"].get(k, {}).get("median_ms") for k in KERNEL_ORDER}
        finite = [v for v in values.values() if v is not None and v > 0]
        scale = max(finite) if finite else 1.0
        cells = []
        for kernel in KERNEL_ORDER:
            value = values[kernel]
            if value is None:
                cells.append(f'<td class="k-{kernel}"><span class="no">not timed</span></td>')
            else:
                ratio = max(0.015, min(1.0, value / scale))
                cells.append(
                    f'<td class="k-{kernel}"><span class="num-bar" style="--v:{ratio:.3f}">'
                    f'<b>{fmt_ms(value)}</b><i></i></span></td>'
                )
        job_rows.append(
            f'<tr><th scope="row">{escape(job["title"])}</th>{"".join(cells)}</tr>'
        )
    jobs_table = (
        '<div class="table-wrap"><table class="ev__table ev__table--num timing">'
        '<thead><tr><th scope="col">Ordinary job</th><th scope="col">Catallax 0.9.0</th>'
        '<th scope="col">OpenCASCADE 8.0.1.2.0</th><th scope="col">SolidCraft v0.79.0</th></tr></thead>'
        '<tbody>' + "".join(job_rows) + '</tbody></table></div>'
    )
    jobs_lede = (
        f'Median of {data["timing"]["repeats"]} measured runs after one warm-up job per kernel, '
        f'tools used in the same order. Bars are relative to the largest median in the same row only; '
        f'a shorter bar is less elapsed time on that job, not a claim of general speed. Save jobs include '
        f'building the solid and writing the file. The last job changes one width early in a 20-step part: '
        f'Catallax and OpenCASCADE rebuild the edited part, while SolidCraft applies its native parameter change. '
        f'Exact samples and whole-process walls are in {raw_link("the raw data", "#timing")}.'
    )

    # SolidDraft table
    sd_rows = []
    for step in data["soliddraft"]["steps"]:
        sd_rows.append(
            f'<tr><th scope="row">{escape(step["name"])}</th>'
            f'<td>{fmt_ms(step["median_ms"])}</td>'
            f'<td><small>{escape(", ".join(fmt_ms(v) for v in step["samples_ms"]))}</small></td></tr>'
        )
    sd_table = (
        '<div class="table-wrap"><table class="ev__table ev__table--num">'
        '<thead><tr><th scope="col">Whole step in SolidDraft v0.11.2</th><th scope="col">Median</th>'
        f'<th scope="col">Three runs</th></tr></thead><tbody>{"".join(sd_rows)}</tbody></table></div>'
    )
    sd_lede = (
        f'SolidDraft v0.11.2 is the application built on Catallax. These are whole person steps driven over '
        f'its local MCP server, as client round-trip wall time: new part, sketch and extrude a 40 × 30 mm '
        f'plate 10 mm deep, round one edge 2 mm, drill an 8 mm hole, check the part, save STEP, and reopen '
        f'the saved file and measure it. The application ran under a virtual display on the same machine; '
        f'each run started the app afresh. These are not kernel bars and are not mixed into the job table. '
        f'Raw calls are in {raw_link("the raw data", "#soliddraft")}.'
    )

    # Method / caveats
    versions_rows = "".join(
        f'<tr><th scope="row">{escape(KERNEL_SHORT[k])}</th><td>{escape(KERNEL_NAMES[k])}</td>'
        f'<td>{escape(data["labels"].get("catallax_revision" if k == "catallax" else ("occt" if k == "occt" else "solidcraft"), ""))}</td></tr>'
        for k in KERNEL_ORDER
    )
    caveats = [
        f'Catallax {escape(cat["catallax"])} passed {totals["catallax"]["passed"]} of {totals["catallax"]["total"]} cases. '
        f'It wrote STEP and IGES for every save case except the cone frustum, whose IGES export is refused '
        f'(<code>iges.unrepresentable-definition</code>). All other Catallax lines passed every case.',
        f'OpenCASCADE passed {totals["occt"]["passed"]} of {totals["occt"]["total"]}. It has no bend or twist command, '
        f'no G2 edge blend, failed the unequal-mitre fillet, and reports no error bound for weight; those cases fail.',
        f'SolidCraft passed {totals["solidcraft"]["passed"]} of {totals["solidcraft"]["total"]}. It has no bend or twist '
        f'command, reported a circular section where the G2 case asks for a smooth section, refused the loose cone cut, '
        f'and its IGES cylinder read back 0.9% high; those cases fail. It reports no error bound for weight.',
        'On the ellipse loft case, SolidCraft reports the exact formula volume and Catallax reads the same value '
        'from its STEP; OpenCASCADE 8.0.1.2.0 reads that STEP 0.24% high. The case counts for SolidCraft because '
        'a second program reads the formula volume; the OpenCASCADE reading is recorded in the raw data.',
        'Capability cases are a fixed sample of five per line, not a full feature matrix or a proof for all inputs. '
        'Outside checks use closed forms or independent readers; they do not prove set equality.',
        'Timings are one Oracle Cloud worker with one pinned core and no other jobs; they are not a general '
        'speed ranking. Opening coverage is reported with timeouts and failures so a missing file cannot hide '
        'behind a median. Whole-process walls and every opening record are in the raw data.',
    ]
    caveat_html = "".join(f"<li>{item}</li>" for item in caveats)
    method_html = (
        f'<div class="table-wrap"><table class="ev__table"><thead><tr><th scope="col">Kernel</th>'
        f'<th scope="col">Version</th><th scope="col">Revision / build</th></tr></thead>'
        f'<tbody>{versions_rows}</tbody></table></div>'
        f'<p><b>Machine.</b> {escape(machine["description"])}; {escape(str(machine.get("cpu") or ""))}; '
        f'{escape(str(machine.get("cpus") or ""))} logical CPUs. Core {escape(str(machine.get("core")))} pinned '
        f'with taskset; one-minute load average {load1(machine.get("loadavg_start"))} at start and '
        f'{load1(machine.get("loadavg_end"))} after opening. One thread per tool where the tool exposes it. '
        f'{method_link("Method and raw data", "")}.</p>'
        f'<p><b>Opening.</b> 300 public STEP files, every tenth file of the P1 3,000-file selection sorted by '
        f'size, each with a recorded SHA-256; the same 30 s wall limit applies to every kernel. The displayed '
        f'time is each tool\'s internal open time; process start is excluded and recorded as wall time in the '
        f'raw data. Median and 90th percentile use only files opened within the limit; timeouts and failures are '
        f'listed separately.</p>'
        f'<p><b>Jobs.</b> Ten jobs with three measured runs after one warm-up job per kernel. Construction is '
        f'timed for build jobs; Save jobs include export. Catallax uses <code>site_probe build</code>, '
        f'OpenCASCADE its runner and SolidCraft its CLI timings; measurement and inspection calls are excluded '
        f'from the build timers. The 20-step edit is a full rebuild for Catallax and OpenCASCADE and a native '
        f'<code>parameters.change</code> for SolidCraft.</p>'
        f'<p><b>SolidDraft.</b> Rows are MCP round-trip wall times of whole person steps on three fresh '
        f'application runs under xvfb; they are not kernel measurements and are not included in the job bars.</p>'
    )

    older = (
        '<p>Earlier comparisons are kept on dated pages: '
        '<a href="compare-2026-11.html">November 2026 three-kernel run</a>, '
        '<a href="comparison-2026-12.html">December 2026 five-tool target comparison</a>, '
        '<a href="comparison-2026-10.html">October 2026 five-tool target comparison</a>.</p>'
    )

    body = f'''
<main id="main" class="read ev">
  <header class="read__head">
    {head_html}
  </header>
  <p class="ev__lede">{lede}</p>
  {status}

  <section id="capability" aria-labelledby="capability-h">
    <h2 class="ev__h" id="capability-h">Capability cases</h2>
    <p>{cap_lede}</p>
    {cap_table}
    <p class="mono ev__tags">{raw_link("Raw capability records", "#capability")} · {method_link("Cases, truth and tolerances", "#capability")}</p>
  </section>

  <section id="lines" aria-labelledby="lines-h">
    <h2 class="ev__h" id="lines-h">Each line and case</h2>
    <p>The line names link to the fixed cases below. Every number on this page is generated from <a href="compare-results.json">compare-results.json</a> and the <a href="{RAW_BLOB}v0.9.0-comparison.json">raw run file</a>; the method is in the <a href="{RAW_BLOB}v0.9.0-comparison.md">evidence note</a>.</p>
    {''.join(detail_blocks)}
  </section>

  <section id="opening" aria-labelledby="opening-h">
    <h2 class="ev__h" id="opening-h">Opening 300 public STEP files</h2>
    <p>Same files, same 30 s limit, one pinned core. The 300 files are every tenth file of the P1 selection, sorted by size; each is pinned by SHA-256 in the raw data. {raw_link("Per-file records and walls", "#opening")} · {method_link("Opening method", "#opening")}.</p>
    {opening_table}
  </section>

  <section id="jobs" aria-labelledby="jobs-h">
    <h2 class="ev__h" id="jobs-h">Ordinary jobs</h2>
    <p>{jobs_lede}</p>
    {jobs_table}
  </section>

  <section id="soliddraft" aria-labelledby="soliddraft-h">
    <h2 class="ev__h" id="soliddraft-h">SolidDraft v0.11.2 whole steps</h2>
    <p>{sd_lede}</p>
    {sd_table}
  </section>

  <section id="method" aria-labelledby="method-h">
    <h2 class="ev__h" id="method-h">Versions and method</h2>
    {method_html}
    <h3>What this run does not claim</h3>
    <ul class="ev__list">{caveat_html}</ul>
    <h3>Earlier comparisons</h3>
    {older}
  </section>
</main>
'''
    source = ("Method and raw data", RAW_BLOB + "v0.9.0-comparison.md", "v0.9.0 comparison")
    return pages.chrome("Compare", "Catallax 0.9.0, OpenCASCADE 8.0.1.2.0 and SolidCraft v0.79.0 on 65 fixed capability cases, ten ordinary jobs, 300 public STEP files and SolidDraft whole steps.", "compare.html", 0, "compare.html", body, source)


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


def write_evidence(data, raw_path):
    lines = []
    labels = data["labels"]
    lines.append("# Kernel comparison, Catallax 0.9.0 (pre-release)\n")
    lines.append(f"Measured {data['measured_on']} on {data['machine']['description']} "
                 f"({data['machine'].get('cpu') or ''}), one pinned core, no other jobs. "
                 "Catallax 0.9.0 is the upcoming release built from main at "
                 f"`{labels['catallax_revision']}`; Cargo still reports 0.8.0. This note and the site page "
                 "are held in a draft until the measurement reruns on the release tag.\n")
    lines.append("## Versions\n")
    lines.append("| Kernel | Version | Revision or build |")
    lines.append("|---|---|---|")
    lines.append(f"| Catallax | 0.9.0 (pre-release) | `{labels['catallax_revision']}` |")
    lines.append(f"| OpenCASCADE | {labels['occt']} | cadquery-ocp {labels['occt']} (OCP Python bindings) |")
    lines.append(f"| SolidCraft | {labels['solidcraft']} | published Linux x86_64 release archive |")
    lines.append(f"| SolidDraft | {labels['soliddraft']} | published Linux x86_64 release tarball, app under xvfb |")
    lines.append("\n## Capability cases\n")
    lines.append("Thirteen lines, five fixed cases each (loft has six), 65 cases total, declared in "
                 "`tools/kernel-site/cases.py` before the run. A case counts only when the kernel answers and "
                 "the result passes the outside check recorded with that case: formula, stored reference, "
                 "section or drawing length, or stated error interval. OpenCASCADE reads exported STEP and "
                 "IGES. For SolidCraft, Catallax is a second outside reader where OpenCASCADE and the formula "
                 "differ.\n")
    lines.append("| Line | Catallax 0.9.0 | OpenCASCADE 8.0.1.2.0 | SolidCraft v0.79.0 |")
    lines.append("|---|---|---|---|")
    for line in data["lines"]:
        c = line["counts"]
        lines.append(f"| {line['title']} | {c['catallax']['passed']} / {c['catallax']['total']} | "
                     f"{c['occt']['passed']} / {c['occt']['total']} | "
                     f"{c['solidcraft']['passed']} / {c['solidcraft']['total']} |")
    t = data["totals"]
    lines.append(f"| All lines | {t['catallax']['passed']} / {t['catallax']['total']} | "
                 f"{t['occt']['passed']} / {t['occt']['total']} | "
                 f"{t['solidcraft']['passed']} / {t['solidcraft']['total']} |")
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
                 "percentile use files opened within the limit; timeouts and failures are counted separately.\n")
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
    lines.append("- Cases are a fixed sample of five per line, not a complete feature matrix.")
    lines.append("- Catallax passes all capability lines except IGES export of the cone frustum "
                 "(`iges.unrepresentable-definition`).")
    lines.append("- OpenCASCADE 8.0.1.2.0 has no bend/twist command, no G2 edge blend, failed the unequal-mitre "
                 "fillet, and states no weight error bound; those cases fail.")
    lines.append("- SolidCraft v0.79.0 has no bend/twist command, reported a circular section for the G2 case, "
                 "refused the loose cone cut, and its IGES cylinder reads back 0.9% high; those cases fail. It "
                 "states no weight error bound.")
    lines.append("- SolidCraft ellipse loft: SolidCraft reports the formula volume and Catallax reads the same "
                 "from its STEP; OpenCASCADE reads that STEP 0.24% high. The raw data records both readings.")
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
    PAGE_PATH.write_text(render_page(data))
    INDEX_PATH.write_text(apply_index(data, INDEX_PATH.read_text()))
    print("wrote compare-results.json, compare.html, index.html, raw evidence and note")


if __name__ == "__main__":
    main()
