#!/usr/bin/env python3
"""Measure Catallax, OpenCASCADE and SolidCraft on the fixed comparison cases.

One command runs the whole comparison on a quiet machine:

    python3 tools/kernel-site/measure.py --out OUTDIR \
        --catallax-verify ... --site-probe ... --guard-probe ... \
        --occt-python ... --occt-runner ... \
        --solidcraft-cli ... --solidcraft-runner ... \
        --core 8 --open-dir CENSUS300 --open-files tools/kernel-site/open-files.json

Modes: capability, timing, opening (comma separated, default all).
The output directory holds raw JSON plus the per-file opening logs.  No
private paths are written to the public projection; measure.py itself only
writes raw local results.
"""
from __future__ import annotations

import argparse
import copy
import hashlib
import json
import os
import platform
import shutil
import signal
import statistics
import subprocess
import sys
import tempfile
import time
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import cases  # noqa: E402
import catallax_adapter as ca  # noqa: E402

DEFAULT_ROOT = HERE.parents[1]
OPEN_TIMEOUT = 30.0  # same wall limit for every kernel and every open job
THREAD_ENV = {
    "RAYON_NUM_THREADS": "1",
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
}


def log(message):
    print(message, file=sys.stderr, flush=True)


def run_cmd(cmd, *, timeout=180, env=None, input_text=None, prefix=None, cwd=None):
    full = (list(prefix) + list(cmd)) if prefix else list(cmd)
    started = time.perf_counter()
    proc = subprocess.Popen(
        full, stdin=subprocess.PIPE if input_text is not None else subprocess.DEVNULL,
        stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, env=env, cwd=cwd,
        start_new_session=True)
    try:
        stdout, stderr = proc.communicate(input=input_text, timeout=timeout)
        wall = time.perf_counter() - started
        return {"returncode": proc.returncode, "stdout": stdout or "",
                "stderr": stderr or "", "wall_s": wall, "timeout": False}
    except subprocess.TimeoutExpired:
        try:
            os.killpg(proc.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
        stdout, stderr = proc.communicate()
        return {"returncode": None, "stdout": stdout or "",
                "stderr": stderr or "", "wall_s": time.perf_counter() - started,
                "timeout": True}


def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def ensure_public(key, cache_dir):
    meta = cases.PUBLIC_STEP[key]
    cache_dir.mkdir(parents=True, exist_ok=True)
    target = cache_dir / (key + ".step")
    if target.exists() and sha256_file(target) == meta["sha256"]:
        return target
    url = meta["url"]
    log(f"downloading {key} from {url}")
    with urllib.request.urlopen(url, timeout=120) as response:
        data = response.read()
    got = hashlib.sha256(data).hexdigest()
    if got != meta["sha256"]:
        raise RuntimeError(f"{key} sha256 {got} != {meta['sha256']}")
    target.write_bytes(data)
    return target


def resolve_value(value, root, public_cache):
    if isinstance(value, str):
        if value.startswith("public:"):
            return str(ensure_public(value[7:], public_cache))
        if value.startswith("repo:"):
            return str(root / value[5:])
        if value.startswith("site-cache:"):
            return value[len("site-cache:"):]
        if value.startswith(("crates/", "tools/")) and (root / value).exists():
            return str(root / value)
        return value
    if isinstance(value, list):
        return [resolve_value(item, root, public_cache) for item in value]
    if isinstance(value, dict):
        return {key: resolve_value(item, root, public_cache) for key, item in value.items()}
    return value


def resolved_case(case, root, public_cache, open_dir=None):
    result = copy.deepcopy(case)
    result["params"] = resolve_value(result["params"], root, public_cache)
    if result["params"].get("op") in ("open", "save", "move_face", "drill", "slot",
                                      "mirror_unite", "round_edge", "round_rim",
                                      "hollow", "section", "drawing"):
        model_id = result["params"].get("model_id")
        if model_id and open_dir is not None:
            result["params"]["file"] = str(Path(open_dir) / (model_id + ".step"))
    return result


def machine_info():
    cpu = ""
    try:
        for line in Path("/proc/cpuinfo").read_text().splitlines():
            if line.startswith("model name"):
                cpu = line.split(":", 1)[1].strip()
                break
    except OSError:
        pass
    return {
        "platform": platform.platform(),
        "kernel": platform.release(),
        "machine": platform.machine(),
        "cpu": cpu,
        "cpus": os.cpu_count(),
        "python": platform.python_version(),
        "loadavg_start": list(os.getloadavg()),
    }


def call_occt(spec, outdir, args):
    spec_path = Path(outdir) / "spec.json"
    spec_path.parent.mkdir(parents=True, exist_ok=True)
    spec_path.write_text(json.dumps(spec))
    env = dict(os.environ, **THREAD_ENV)
    res = run_cmd([args.occt_python, args.occt_runner, str(spec_path), str(outdir)],
                  timeout=args.timeout, env=env, prefix=args.prefix)
    return parse_runner_result(res, "occt")


def call_solidcraft(spec, outdir, args):
    outdir = Path(outdir)
    home = outdir / "home"
    home.mkdir(parents=True, exist_ok=True)
    spec_path = outdir / "spec.json"
    spec_path.write_text(json.dumps(spec))
    env = dict(os.environ, **THREAD_ENV, SOLIDCRAFT_CLI=args.solidcraft_cli)
    res = run_cmd([sys.executable, args.solidcraft_runner, str(spec_path),
                   str(outdir), str(home)],
                  timeout=args.timeout, env=env, prefix=args.prefix)
    return parse_runner_result(res, "solidcraft")


def parse_runner_result(res, name):
    if res["timeout"]:
        return {"status": "timeout", "error": f"{name} timeout"}
    text = (res["stdout"] or "").strip()
    lines = [line for line in text.splitlines() if line.strip()]
    if lines:
        try:
            record = json.loads(lines[-1])
        except Exception:
            record = None
        if isinstance(record, dict):
            record.setdefault("runner_wall_s", res["wall_s"])
            if res["returncode"] != 0 and record.get("status") == "answered":
                record["status"] = "failed"
                record["error"] = res["stderr"][-800:]
            return record
    return {"status": "failed", "error": (res["stderr"] or text)[-1200:],
            "returncode": res["returncode"], "runner_wall_s": res["wall_s"]}


def run_capability(args, out, state):
    public_cache = out / "public"
    records = []
    results = {}
    capability_path = out / "capability-results.json"
    if capability_path.exists():
        results = json.loads(capability_path.read_text())
    kernels = args.kernels
    for kernel in kernels:
        for case in cases.CASES:
            key = case["id"] + "/" + kernel
            if key in results and results[key].get("result", {}).get("status") in ("answered", "refused", "not_expressible"):
                continue
            resolved = resolved_case(case, args.root, public_cache, Path(args.open_dir))
            outdir = out / "capability" / kernel / case["id"]
            outdir.mkdir(parents=True, exist_ok=True)
            log(f"capability {kernel} {case['id']}")
            if kernel == "catallax":
                tools = {
                    "root": str(args.root),
                    "catallax_verify": args.catallax_verify,
                    "site_probe": args.site_probe,
                    "guard_probe": args.guard_probe,
                    "timeout": args.timeout,
                    "prefix": None,
                }
                try:
                    result = ca.run_catallax(resolved, outdir, tools)
                except Exception as error:
                    result = {"status": "failed", "error": f"{type(error).__name__}: {error}"}
            elif kernel == "occt":
                spec = {"id": case["id"], "kind": case["kind"],
                        "params": resolved["params"], "_export_step": True}
                result = call_occt(spec, outdir, args)
            elif kernel == "solidcraft":
                spec = {"id": case["id"], "kind": case["kind"],
                        "params": resolved["params"], "_export_step": True,
                        "_measure": True}
                result = call_solidcraft(spec, outdir, args)
            else:
                raise ValueError(kernel)
            results[key] = {"case": resolved, "kernel": kernel, "result": result}
            capability_path.write_text(json.dumps(results, indent=1))
    # Cross-read SolidCraft's STEP outputs with the second outside program
    # (Catallax) where OpenCASCADE's STEP reader disagrees.  OCP remains the
    # outside reader for Catallax and SolidCraft; Catallax is also outside
    # SolidCraft, so a file both programs can read is not failed on one
    # reader's disagreement with the formula.
    for key, value in results.items():
        kernel = value["kernel"]
        case = value["case"]
        r = value["result"]
        if kernel == "occt" and case["kind"] == "public_op" and case["params"].get("op") in ("open", "save"):
            r["cross_required"] = True
        if kernel not in ("solidcraft", "occt"):
            continue
        if r.get("status") != "answered" or not r.get("step"):
            continue
        if kernel == "occt" and not r.get("cross_required"):
            continue
        step_path = Path(r["step"])
        if not step_path.exists():
            continue
        outdir = out / "cross" / kernel / case["id"]
        outdir.mkdir(parents=True, exist_ok=True)
        res = run_cmd([args.site_probe, "open", str(step_path), str(outdir)],
                      timeout=args.timeout, env=dict(os.environ, **THREAD_ENV))
        if res["timeout"] or res["returncode"] != 0:
            r["cross_read"] = {"error": "catallax open failed"}
            continue
        lines = [line for line in (res["stdout"] or "").splitlines() if line.strip()]
        try:
            record = json.loads(lines[-1])
        except Exception:
            record = {}
        bodies = record.get("per_body") or []
        if len(bodies) == 1 and bodies[0].get("value") is not None:
            r["cross_read"] = {"volume": bodies[0]["value"],
                               "error": bodies[0].get("error"),
                               "bodies": record.get("bodies")}
        else:
            r["cross_read"] = {"bodies": record.get("bodies"),
                               "error": "not one body"}
    # Outside checks
    check_input = [{"case_id": key.split("/")[0], "kernel": key.split("/")[1],
                    "case": value["case"], "result": value["result"]}
                   for key, value in results.items()]
    check_file = out / "check-input.json"
    check_file.write_text(json.dumps(check_input))
    check_out = out / "check-output.json"
    env = dict(os.environ, **THREAD_ENV)
    res = run_cmd([args.occt_python, str(HERE / "checker.py"), str(check_file), str(check_out)],
                  timeout=args.timeout, env=env)
    if res["timeout"] or res["returncode"] != 0:
        raise RuntimeError("checker failed: " + (res["stderr"] or "")[-1200:])
    checks = json.loads(check_out.read_text())
    for key, value in results.items():
        value["check"] = checks.get(key, {"pass": False, "reason": "no check"})
    out_path = out / "capability.json"
    out_path.write_text(json.dumps(results, indent=1))
    passed = sum(1 for v in results.values() if v.get("check", {}).get("pass"))
    log(f"capability done: {passed}/{len(results)} passed")
    return results


# --------------------------------------------------------------- timing jobs


def catallax_timing_recipe(job, root):
    kind = job["kind"]
    cid = job["id"]
    p = job["params"]
    if kind == "save":
        solid = p["solid"]
        primitive = ca.primitive(solid, "b")
        return ca.recipe("save", [primitive], "b", 4)
    if kind == "edit20":
        raise ValueError("handled separately")
    fake = {"id": cid, "kind": kind, "params": p}
    return ca.build_recipe(fake, root)


def edit20_catallax_recipes(p):
    def one(width):
        w = ca.q(width)
        steps = [
            {"id": "sk", "op": "sketch",
             "plane": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]},
             "loops": [[
                 {"kind": "line", "id": "a", "to": [ca.q(-width / 2), "-20"]},
                 {"kind": "line", "id": "b", "to": [ca.q(width / 2), "-20"]},
                 {"kind": "line", "id": "c", "to": [ca.q(width / 2), "20"]},
                 {"kind": "line", "id": "d", "to": [ca.q(-width / 2), "20"]},
             ]]},
            {"id": "plate", "op": "extrude", "profile": "sk", "distance": "10"},
        ]
        prev = "plate"
        for index, (x, y) in enumerate([(-25 + 10 * i, -10 + 10 * j)
                                        for i in range(6) for j in range(3)]):
            hid = f"h{index}"
            steps.append({"id": hid, "op": "hole", "target": prev,
                          "at": [{"id": "p", "point": [ca.q(x), ca.q(y), "10"],
                                  "direction": ["0", "0", "-1"]}],
                          "diameter": "4", "depth": "through", "tip": "flat"})
            prev = hid
        return ca.recipe("edit20", steps, prev, 4)
    return one(p["width"]), one(p["edited_width"])


def catallax_timing(job, args, outdir):
    p = job["params"]
    kind = job["kind"]
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    if kind == "edit20":
        original, edited = edit20_catallax_recipes(p)
        request = {"recipe": original, "edited_recipe": edited,
                   "measure": False, "step": False, "iges": False}
    else:
        recipe = catallax_timing_recipe(job, args.root)
        request = {"recipe": recipe, "measure": False, "step": False, "iges": False}
        if kind == "save":
            fmt = p.get("format", "step")
            request["step"] = fmt == "step"
            request["iges"] = fmt == "iges"
    req_path = outdir / "request.json"
    req_path.write_text(json.dumps(request))
    res = run_cmd([args.site_probe, "build", str(req_path), str(outdir)],
                  timeout=args.timeout, prefix=args.prefix,
                  env=dict(os.environ, **THREAD_ENV))
    if res["timeout"]:
        return {"status": "timeout"}
    if res["returncode"] != 0:
        return {"status": "failed", "error": res["stderr"][-500:]}
    lines = [line for line in (res["stdout"] or "").splitlines() if line.strip()]
    if not lines:
        return {"status": "failed", "error": "site_probe printed nothing"}
    record = json.loads(lines[-1])
    if record.get("outcome") != "built":
        return {"status": "failed", "error": json.dumps(record)[:600]}
    if kind == "edit20":
        ms = record.get("edit_build_ms")
    elif kind == "save":
        fmt = p.get("format", "step")
        ms = record.get("build_ms", 0.0) + record.get(
            "step_ms" if fmt == "step" else "iges_ms", 0.0)
        if (fmt == "step" and "step_error" in record) or (fmt == "iges" and "iges_error" in record):
            return {"status": "failed", "error": json.dumps(record)[:600]}
    else:
        ms = record.get("build_ms")
    if ms is None:
        return {"status": "failed", "error": "no timing in " + json.dumps(record)[:400]}
    return {"status": "answered", "ms": float(ms), "raw": record}


def occt_timing(job, args, outdir):
    kind = job["kind"]
    spec = {"id": job["id"], "kind": kind, "params": job["params"],
            "_export_step": kind == "save"}
    if kind == "edit20":
        spec["_export_step"] = False
    result = call_occt(spec, outdir, args)
    if result.get("status") in ("answered", "ok"):
        ms = result.get("edit_ms") if kind == "edit20" else result.get("ms")
        if ms is None:
            return {"status": "failed", "error": "no ms", "raw": result}
        return {"status": "answered", "ms": float(ms), "raw": result}
    return result


def solidcraft_timing(job, args, outdir):
    spec = {"id": job["id"], "kind": job["kind"], "params": job["params"],
            "_export_step": True, "_measure": False, "_timing": True}
    result = call_solidcraft(spec, outdir, args)
    if result.get("status") == "answered":
        ms = result.get("edit_ms") if job["kind"] == "edit20" else result.get("ms")
        if ms is None:
            return {"status": "failed", "error": "no ms", "raw": result}
        return {"status": "answered", "ms": float(ms), "raw": result}
    return result


def run_timing(args, out, state):
    results = {}
    timing_path = out / "timing.json"
    if timing_path.exists():
        results = json.loads(timing_path.read_text())
    kernels = args.kernels
    repeats = args.repeat
    # Warmup one job per kernel, then measured repeats with alternating order.
    warm_job = cases.TIMING_JOBS[1]
    for kernel in kernels:
        work = out / "timing-work" / kernel / "warmup"
        if kernel == "catallax":
            catallax_timing(warm_job, args, work)
        elif kernel == "occt":
            occt_timing(warm_job, args, work)
        else:
            solidcraft_timing(warm_job, args, work)
    for job in cases.TIMING_JOBS:
        jid = job["id"]
        results.setdefault(jid, {})
        for kernel in kernels:
            samples = results[jid].get(kernel, {}).get("samples", [])
            order = list(kernels)
            if repeats % 2 == 0:
                order.reverse()
            for sample_index in range(len(samples), repeats):
                for index, k in enumerate(order):
                    work = out / "timing-work" / k / jid / f"{sample_index}-{index}"
                    if k == "catallax":
                        record = catallax_timing(job, args, work)
                    elif k == "occt":
                        record = occt_timing(job, args, work)
                    else:
                        record = solidcraft_timing(job, args, work)
                    if k != kernel:
                        continue
                    samples.append(record)
                results[jid][kernel] = {"title": job["title"], "kind": job["kind"],
                                        "samples": samples}
                timing_path.write_text(json.dumps(results, indent=1))
            valid = [s["ms"] for s in samples if s.get("status") == "answered"]
            log(f"timing {jid} {kernel}: {len(valid)}/{len(samples)} " +
                (f"median {statistics.median(valid):.3f} ms" if valid else "no value"))
    # summarize median of samples
    summary = {}
    for job in cases.TIMING_JOBS:
        jid = job["id"]
        summary[jid] = {"title": job["title"], "kind": job["kind"], "kernels": {}}
        for kernel in kernels:
            samples = results.get(jid, {}).get(kernel, {}).get("samples", [])
            good = [float(s["ms"]) for s in samples if s.get("status") == "answered"]
            summary[jid]["kernels"][kernel] = {
                "ms_median": statistics.median(good) if good else None,
                "samples_ms": good,
                "failures": [s for s in samples if s.get("status") != "answered"],
            }
    out_path = out / "timing-summary.json"
    out_path.write_text(json.dumps({"repeats": repeats, "jobs": summary}, indent=1))
    return summary


# --------------------------------------------------------------- opening jobs


def percentile(values, fraction):
    if not values:
        return None
    ordered = sorted(values)
    if len(ordered) == 1:
        return ordered[0]
    position = fraction * (len(ordered) - 1)
    low = int(position)
    high = min(low + 1, len(ordered) - 1)
    weight = position - low
    return ordered[low] * (1 - weight) + ordered[high] * weight


def open_one_catallax(path, args, work):
    dummy = work / "out"
    res = run_cmd([args.site_probe, "open", str(path), str(dummy), "--timing-only"],
                  timeout=OPEN_TIMEOUT, prefix=args.prefix,
                  env=dict(os.environ, **THREAD_ENV))
    if res["timeout"]:
        return {"status": "timeout", "seconds": OPEN_TIMEOUT, "timeout": True}
    if res["returncode"] != 0:
        return {"status": "failed", "error": res["stderr"][-500:]}
    lines = [line for line in (res["stdout"] or "").splitlines() if line.strip()]
    if not lines:
        return {"status": "failed", "error": "site_probe printed nothing"}
    record = json.loads(lines[-1])
    if record.get("outcome") != "opened":
        return {"status": "refused", "error": json.dumps(record)[:500]}
    ms = record["open_ms"]
    return {"status": "answered", "ms": float(ms), "seconds": float(ms) / 1000.0,
            "wall_s": res["wall_s"], "timeout": False}


def open_one_other(kernel, path, args, work):
    spec = {"id": path.stem, "kind": "open_timer", "params": {"source": str(path)}}
    if kernel == "occt":
        spec_path = work / "spec.json"
        spec_path.write_text(json.dumps(spec))
        env = dict(os.environ, **THREAD_ENV)
        res = run_cmd([args.occt_python, args.occt_runner, str(spec_path), str(work / "out")],
                      timeout=OPEN_TIMEOUT, env=env, prefix=args.prefix)
        record = parse_runner_result(res, "occt")
    else:
        home = work / "home"
        home.mkdir(parents=True, exist_ok=True)
        spec_path = work / "spec.json"
        spec_path.write_text(json.dumps(spec))
        env = dict(os.environ, **THREAD_ENV, SOLIDCRAFT_CLI=args.solidcraft_cli)
        res = run_cmd([sys.executable, args.solidcraft_runner, str(spec_path),
                       str(work / "out"), str(home)],
                      timeout=OPEN_TIMEOUT, env=env, prefix=args.prefix)
        record = parse_runner_result(res, "solidcraft")
    if res["timeout"] or record.get("status") == "timeout":
        return {"status": "timeout", "seconds": OPEN_TIMEOUT, "timeout": True}
    if record.get("status") != "answered":
        return {"status": "failed", "error": json.dumps(record)[:500],
                "wall_s": res["wall_s"]}
    ms = record.get("open_ms")
    if ms is None:
        ms = record.get("ms", 0.0)
    return {"status": "answered", "ms": float(ms), "seconds": float(ms) / 1000.0,
            "wall_s": res["wall_s"], "timeout": False}


def run_opening(args, out, state):
    spec = json.loads(Path(args.open_files).read_text())
    files = spec["files"]
    summary = {}
    for kernel in args.kernels:
        log_path = out / f"opening-{kernel}.jsonl"
        done = {}
        if log_path.exists():
            for line in log_path.read_text().splitlines():
                if line.strip():
                    item = json.loads(line)
                    done[item["model_id"]] = item
        work = out / "opening-work" / kernel
        work.mkdir(parents=True, exist_ok=True)
        if kernel != "occt":
            (work / "out").mkdir(parents=True, exist_ok=True)
        with open(log_path, "a") as handle:
            for index, item in enumerate(files):
                model_id = item["model_id"]
                if model_id in done:
                    continue
                path = Path(args.open_dir) / (model_id + ".step")
                if not path.exists():
                    record = {"status": "missing", "error": str(path)}
                elif kernel == "catallax":
                    record = open_one_catallax(path, args, work)
                else:
                    record = open_one_other(kernel, path, args, work)
                record["model_id"] = model_id
                record["sha256"] = item.get("sha256")
                record["bytes"] = item.get("bytes")
                done[model_id] = record
                handle.write(json.dumps(record) + "\n")
                handle.flush()
                if (index + 1) % 25 == 0:
                    log(f"opening {kernel}: {index + 1}/{len(files)}")
        rows = [done[item["model_id"]] for item in files if item["model_id"] in done]
        good = [r["seconds"] for r in rows if r.get("status") == "answered"]
        timeouts = sum(1 for r in rows if r.get("status") == "timeout")
        refused = sum(1 for r in rows if r.get("status") not in ("answered", "timeout"))
        summary[kernel] = {
            "files": len(files),
            "opened": len(good),
            "timeouts": timeouts,
            "failed": refused,
            "limit_s": OPEN_TIMEOUT,
            "median_s": statistics.median(good) if good else None,
            "p90_s": percentile(good, 0.9) if good else None,
            "max_s": max(good) if good else None,
            "total_opened_s": sum(good),
            "loadavg_end": list(os.getloadavg()),
        }
        log(f"opening {kernel}: opened {len(good)}/{len(files)}, "
            f"timeouts {timeouts}, failed {refused}, median "
            f"{summary[kernel]['median_s']}, p90 {summary[kernel]['p90_s']}")
    (out / "opening-summary.json").write_text(json.dumps(summary, indent=1))
    return summary


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=DEFAULT_ROOT)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--modes", default="capability,timing,opening")
    parser.add_argument("--kernels", default="catallax,occt,solidcraft")
    parser.add_argument("--catallax-verify", default="catallax-verify")
    parser.add_argument("--site-probe", default="site_probe")
    parser.add_argument("--guard-probe", default="guard_probe")
    parser.add_argument("--occt-python", default=sys.executable)
    parser.add_argument("--occt-runner", default=str(HERE / "occt_runner.py"))
    parser.add_argument("--solidcraft-cli", default="solidcraft-cli")
    parser.add_argument("--solidcraft-runner", default=str(HERE / "solidcraft_runner.py"))
    parser.add_argument("--core", type=int, default=None)
    parser.add_argument("--timeout", type=float, default=180.0)
    parser.add_argument("--repeat", type=int, default=3)
    parser.add_argument("--open-files", default=str(HERE / "open-files.json"))
    parser.add_argument("--open-dir", default=str(HERE / "open300"))
    parser.add_argument("--labels", default="{}",
                        help="JSON labels for kernels, e.g. '{\"catallax\": \"0.9.0\"}'")
    args = parser.parse_args()
    args.kernels = [item.strip() for item in args.kernels.split(",") if item.strip()]
    args.modes = [item.strip() for item in args.modes.split(",") if item.strip()]
    args.prefix = ["taskset", "-c", str(args.core)] if args.core is not None else None
    args.root = args.root.resolve()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    labels = json.loads(args.labels)
    meta = {"machine": machine_info(), "labels": labels,
            "settings": {"core": args.core, "open_timeout_s": OPEN_TIMEOUT,
                         "repeat": args.repeat},
            "kernels": args.kernels}
    (out / "run-meta.json").write_text(json.dumps(meta, indent=1))
    state = {}
    if "capability" in args.modes:
        state["capability"] = run_capability(args, out, state)
    if "timing" in args.modes:
        state["timing"] = run_timing(args, out, state)
    if "opening" in args.modes:
        state["opening"] = run_opening(args, out, state)
    log("done")


if __name__ == "__main__":
    main()
