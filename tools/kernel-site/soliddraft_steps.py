#!/usr/bin/env python3
"""Time whole steps in SolidDraft v0.11.2 over its local MCP server.

Not part of the kernel bars. SolidDraft is the desktop application built on
Catallax; each step is the round trip of the MCP tool call(s) a person step
uses. The app is started under xvfb-run for each repeat and killed afterwards.
"""
from __future__ import annotations

import argparse
import json
import os
import signal
import subprocess
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path


def rpc(port, payload, timeout=60):
    data = json.dumps(payload).encode()
    req = urllib.request.Request(
        f"http://127.0.0.1:{port}/mcp", data=data,
        headers={"Content-Type": "application/json",
                 "Accept": "application/json, text/event-stream"},
        method="POST")
    with urllib.request.urlopen(req, timeout=timeout) as response:
        body = response.read().decode()
    return json.loads(body) if body.strip() else {}


def parse_tool_result(response):
    result = response.get("result") or {}
    if result.get("isError"):
        return {"ok": False, "error": result}
    structured = result.get("structuredContent")
    if structured is not None:
        return {"ok": True, "value": structured}
    content = result.get("content") or []
    for item in content:
        if item.get("type") == "text":
            try:
                return {"ok": True, "value": json.loads(item.get("text", ""))}
            except Exception:
                return {"ok": True, "value": item.get("text", "")}
    return {"ok": True, "value": result}


def start_app(app, lib_dir, home, port, work, log):
    home.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ)
    env["HOME"] = str(home)
    env["LD_LIBRARY_PATH"] = str(lib_dir) + (":" + env["LD_LIBRARY_PATH"] if env.get("LD_LIBRARY_PATH") else "")
    handle = open(log, "w")
    proc = subprocess.Popen(
        ["xvfb-run", "-a", str(app), "--mcp", str(port), "--no-assistant",
         "--theme", "dark"],
        stdout=handle, stderr=handle, env=env, cwd=str(work),
        start_new_session=True)
    return proc, handle


def stop_app(proc, handle):
    try:
        if proc.poll() is None:
            os.killpg(os.getpgid(proc.pid), signal.SIGTERM)
            try:
                proc.wait(timeout=5)
            except subprocess.TimeoutExpired:
                os.killpg(os.getpgid(proc.pid), signal.SIGKILL)
                proc.wait(timeout=5)
    except Exception:
        pass
    try:
        handle.close()
    except Exception:
        pass


def wait_ready(port, proc, log):
    init = {"jsonrpc": "2.0", "id": 1, "method": "initialize",
            "params": {"protocolVersion": "2025-03-26", "capabilities": {},
                       "clientInfo": {"name": "site-compare", "version": "1"}}}
    deadline = time.time() + 30
    last = None
    while time.time() < deadline:
        if proc.poll() is not None:
            raise RuntimeError("app exited: " + log.read_text()[-1000:])
        try:
            response = rpc(port, init, timeout=5)
            if response.get("result"):
                rpc(port, {"jsonrpc": "2.0", "method": "notifications/initialized"})
                return
        except Exception as error:
            last = error
            time.sleep(0.2)
    raise RuntimeError(f"app did not answer MCP initialize: {last} " + log.read_text()[-1000:])


def call(port, tool, arguments):
    started = time.perf_counter()
    try:
        response = rpc(port, {"jsonrpc": "2.0", "id": 100, "method": "tools/call",
                              "params": {"name": tool, "arguments": arguments}})
        ms = (time.perf_counter() - started) * 1000.0
        parsed = parse_tool_result(response)
        return {"tool": tool, "ms": ms, **parsed}
    except Exception as error:
        return {"tool": tool, "ms": (time.perf_counter() - started) * 1000.0,
                "ok": False, "error": f"{type(error).__name__}: {error}"}


def one_repeat(args, repeat, work):
    port = args.port + repeat
    run_dir = work / f"run-{repeat}"
    run_dir.mkdir(parents=True, exist_ok=True)
    log_path = run_dir / "app.log"
    proc, handle = start_app(args.app, args.lib_dir, run_dir / "home", port, run_dir, log_path)
    calls = []
    steps = {}
    try:
        wait_ready(port, proc, log_path)

        def do(step, tool, arguments):
            result = call(port, tool, arguments)
            calls.append({"step": step, **result})
            steps.setdefault(step, {"calls": [], "ok": True})
            steps[step]["calls"].append(result)
            steps[step]["ms"] = steps[step].get("ms", 0.0) + result["ms"]
            if not result.get("ok"):
                steps[step]["ok"] = False
            return result

        do("new part", "new_part", {})
        sk = do("sketch and extrude a plate", "sketch",
                {"plane": "top", "shapes": [{"shape": "rectangle",
                                              "center": [20, 15, 0],
                                              "width": 40, "height": 30}]})
        sketch_name = "Sketch1"
        if sk.get("ok"):
            value = sk.get("value")
            if isinstance(value, dict):
                for key in ("name", "sketch", "created"):
                    if isinstance(value.get(key), str):
                        sketch_name = value[key]
                        break
        ex = do("sketch and extrude a plate", "extrude",
                {"sketch": sketch_name, "depth": 10, "flip": False})
        body_name = "Boss-Extrude1"
        if isinstance(ex.get("value"), dict):
            created = ex["value"].get("created")
            if isinstance(created, list) and created:
                first = created[0]
                if isinstance(first, str):
                    body_name = first
                elif isinstance(first, dict) and first.get("name"):
                    body_name = first["name"]
        do("round an edge", "fillet",
           {"edges": [f"{body_name} \u00b7 Edge 5"], "radius": 2})
        do("drill a hole", "hole",
           {"face": f"{body_name} \u00b7 End cap",
            "points": [[20, 15, 10]], "diameter": 8})
        summary = do("check the part", "model_summary", {})
        step_path = run_dir / "part.step"
        do("save STEP", "export_step", {"path": str(step_path)})
        do("reopen and measure", "new_part", {})
        preview = do("reopen and measure", "preview_import", {"path": str(step_path)})
        token = None
        value = preview.get("value")
        if isinstance(value, dict):
            token = value.get("preview_token") or value.get("token")
            if not token and isinstance(value.get("preview"), dict):
                token = value["preview"].get("token")
        if token:
            do("reopen and measure", "import_step",
               {"path": str(step_path), "decline": [], "preview_token": token})
        do("reopen and measure", "mass_properties", {"name": "Import1"})
    finally:
        stop_app(proc, handle)
    return {"repeat": repeat, "steps": steps, "calls": calls,
            "summary": summary if "summary" in dir() else None}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--app", required=True, type=Path)
    parser.add_argument("--lib-dir", required=True, type=Path,
                        help="directory holding libXcursor.so.1")
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--work", type=Path, default=Path("/tmp/soliddraft-steps"))
    parser.add_argument("--port", type=int, default=47940)
    parser.add_argument("--repeats", type=int, default=3)
    args = parser.parse_args()
    args.work.mkdir(parents=True, exist_ok=True)
    runs = []
    for repeat in range(args.repeats):
        print(f"repeat {repeat + 1}/{args.repeats}", file=sys.stderr, flush=True)
        runs.append(one_repeat(args, repeat, args.work))
    order = ["new part", "sketch and extrude a plate", "round an edge",
             "drill a hole", "check the part", "save STEP", "reopen and measure"]
    summary = {}
    for name in order:
        samples = [r["steps"].get(name, {}).get("ms") for r in runs]
        good = [s for s in samples if s is not None and r_ok(runs, name)]
        summary[name] = {"samples_ms": samples,
                         "median_ms": sorted(good)[len(good) // 2] if good and len(good) % 2 else
                         (sum(sorted(good)[len(good)//2-1:len(good)//2+1]) / 2 if good else None),
                         "ok": bool(good)}
    payload = {"runs": runs, "summary": summary,
               "notes": "client round-trip wall time per MCP call or grouped person step; "
                        "app started under xvfb-run for each repeat, not part of kernel bars"}
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(payload, indent=1))
    print(json.dumps(summary, indent=1))


def r_ok(runs, name):
    return all(run["steps"].get(name, {}).get("ok") for run in runs)


if __name__ == "__main__":
    main()
