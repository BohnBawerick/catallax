#!/usr/bin/env python3
"""Pair the five released SolidDraft edits and compare their exact native answers."""
import argparse
from collections import Counter, defaultdict
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import re
import shutil
import statistics
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import grade

TARGETS = {"bracket": {27: "edit_dimension", 43: "set_value"},
           "drawing": {24: "edit_extrude"},
           "references": {17: "edit_extrude", 18: "edit_dimension"}}
OUTPUTS = ("answer.step", "display.obj", "mesh.txt")
FILES = (*OUTPUTS, "claims.json")
# What the released application says beside its kernel's answers: the command it
# was given, counters, window state and drawing text. Its commit is pinned, so
# this list is complete, and a new kernel statement still has no kind here.
grade.KINDS.update({key: kind for kind, keys in {
    "note": "arguments output rebuild request revision tool undo part planes selection values configurations "
            "auto_apply edit_state drawing title_block feature feature_id slot of origin kernel_origins "
            "carrier_counts carrier_origin_counts features.depth features.entities features.expressions "
            "features.flip features.offset features.plane features.sketch features.state features.through_all "
            "features.type via_assistant bodies_placed live_document mesh method adapter renderer size "
            "questions max_work on_capture_thread wall_ms after",
    "verdict": "annotations.state",
    "bad": "edit_state.failed edit_state.pending",
    "good": "edit_state.display_ready drawing.up_to_date",
}.items() for key in keys.split()})
grade.WORDS["rolled back"] = 1
MEASURED_PAIRS = 9

# Released edit witnesses: integer probes measure an axis extent; (x, y) probes
# measure the topmost intersection at an interior point, away from trim edges.
# The plate's top moves from 10 to 12 mm; the larger boss covers (83.5, 45.25).
DISPLAY_EDITS = {
    "bracket": {27: (0, (0, 120), (-10, 130)), 43: (2, (0, 70), (0, 76.2))},
    "drawing": {24: ((41.25, 19.5), (10,), (12,))},
    "references": {17: ((41.25, 19.5), (10,), (12,)), 18: ((83.5, 45.25), (12,), (32,))},
}

CAPTURE_ANCHOR = '        image::save_buffer(png, &picture.pixels, 960, 720, image::ColorType::Rgba8)?;'
CAPTURE_SCENE = '''        if std::env::var_os("CATALLAX_EDIT_DISPLAY_EVIDENCE").is_some() {
            let encode = |mesh: &soliddraft_app::document::DisplayMesh| {
                let positions: Vec<_> = mesh.positions.iter().map(|p| [p.x, p.y, p.z]).collect();
                let normals: Vec<_> = mesh.normals.iter().map(|p| [p.x, p.y, p.z]).collect();
                serde_json::to_string(&json!({
                    "positions": positions, "indices": mesh.indices,
                    "normals": normals, "face_picks": mesh.face_picks,
                    "face_features": mesh.face_features, "face_appearances": mesh.face_appearances,
                }))
            };
            let mut meshes = doc.meshes.values().map(|mesh| encode(mesh))
                .collect::<Result<Vec<_>, _>>()?;
            meshes.sort_unstable();
            let provisional = doc.provisional_mesh().as_deref().map(encode).transpose()?;
            std::fs::write(png.with_extension("mesh.json"),
                format!(r#"{{"params":{},"meshes":[{}],"provisional":{}}}"#,
                    serde_json::to_string(&doc.tess_params)?, meshes.join(","),
                    provisional.as_deref().unwrap_or("null")))?;
        }
'''


def instrument_scene(app):
    # Scratch copy of the released app; read the Arc<DisplayMesh> drawn by
    # Offscreen::capture. Do not issue a new viewport mesh request here.
    source = app / "crates/soliddraft-cli/src/screenshot.rs"
    text = source.read_text()
    assert text.count(CAPTURE_ANCHOR) == 1, "unexpected released viewport capture"
    source.write_text(text.replace(CAPTURE_ANCHOR, CAPTURE_SCENE + CAPTURE_ANCHOR))

def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def pin(app, sha):
    source = app / "crates/soliddraft-kernel-catallax/src/lib.rs"
    text, count = re.subn(r'(pub const CATALLAX_REVISION: &str = ")[0-9a-f]{40}(";)',
                          rf'\g<1>{sha}\2', source.read_text())
    assert count == 1
    source.write_text(text)


def pin_date(app, epoch):
    source = app / "crates/soliddraft-app/src/drawing/mod.rs"
    text = source.read_text()
    old = "let secs = web_time::SystemTime::now().duration_since(web_time::UNIX_EPOCH).map(|d| d.as_secs()).unwrap_or(0);"
    assert text.count(old) == 1, "unexpected released title-date clock"
    source.write_text(text.replace(old, f"let secs = {epoch}u64;"))


def prepare(app, epoch):
    """Rewrite the released source once for both revisions.

    Returns the adapter manifest as released, for `depend_on`.
    """
    original = (app / "crates/soliddraft-kernel-catallax/Cargo.toml").read_text()
    pin_date(app, epoch)
    instrument_scene(app)
    native = app / "crates/soliddraft-kernel-catallax/src/native.rs"
    source = native.read_text()
    old = "Ok(FaceRef { face: face_pattern, touching: vec![], near })"
    assert source.count(old) == 1, "unexpected released face-selector constructor"
    native.write_text(source.replace(
        old, "Ok(FaceRef { face: Some(face_pattern), touching: vec![], near })"))
    adapter = app / "crates/soliddraft-kernel-catallax/src/lib.rs"
    text = adapter.read_text()
    old = '                radius: native::number(radius, "fillet radius")?,'
    assert text.count(old) == 1, "unexpected released fillet constructor"
    adapter.write_text(text.replace(
        old, old + "\n                overflow: None,\n                corner: None,\n                setback: None,\n                fit: None,"))
    return original


def depend_on(app, original, root, sha):
    """Build the adapter against one kernel checkout and name its revision."""
    text, count = re.subn(
        r'^(catallax-[a-z-]+) = \{ git = "https://github.com/BohnBawerick/catallax", rev = "[0-9a-f]{40}" \}',
        lambda m: f'{m[1]} = {{ path = "{root / "crates" / m[1]}" }}', original, flags=re.M)
    assert count == 13, f"unexpected adapter dependency inventory: {count}"
    (app / "crates/soliddraft-kernel-catallax/Cargo.toml").write_text(text)
    pin(app, sha)


def adapt(app, root):
    """Give the application what one kernel revision's interface needs of it.

    A change of an interface that the released application matches on keeps its
    patch beside the kernel source, so a revision without the change builds the
    application as it was. Returns the names of the patches.
    """
    patches = sorted((root / "ci/edit-app/patches").glob("*.patch"))
    for patch in patches:
        subprocess.run(["git", "-C", str(app), "apply", str(patch.resolve())], check=True)
    return [patch.name for patch in patches]


def released_commit(app):
    """The application commit the checkout stands at."""
    return subprocess.check_output(["git", "-C", str(app), "rev-parse", "HEAD"], text=True).strip()


def build(args):
    """Build one revision's side: every program the measuring job runs from it.

    The two sides are built beside each other, so `built/<revision>` holds
    copies, and the native probes come from the checkout's own target folder.
    """
    built = args.built / args.revision
    built.mkdir(parents=True)
    root, sha = ((args.baseline, os.environ["BASE_SHA"]) if args.revision == "baseline"
                 else (args.candidate, os.environ["HEAD_SHA"]))
    original = prepare(args.app, int(os.environ["SOURCE_DATE_EPOCH"]))
    depend_on(args.app, original, root, sha)
    print(f"Application patches for {args.revision}: {adapt(args.app, root) or 'none'}", flush=True)
    # Both sides must compile the same third-party crates, so the change starts
    # from the versions main's side resolved, where main's side was kept.
    lock = args.built / "baseline/Cargo.lock"
    if args.revision == "candidate" and lock.exists():
        shutil.copyfile(lock, args.app / "Cargo.lock")
    target = args.built.parent / "edit-build"
    subprocess.run(["cargo", "build", "--release", "-p", "soliddraft-cli"], cwd=args.app,
                   env={**os.environ, "CARGO_TARGET_DIR": str(target)}, check=True)
    shutil.copy(args.app / "Cargo.lock", built / "Cargo.lock")
    for binary in (target / "release/soliddraft", root / "target/release/catallax-verify",
                   root / "target/release/examples/edit_answer",
                   root / "target/release/examples/edit_display"):
        shutil.copy(binary, built / binary.name)
    if args.revision == "baseline":
        build_stages(root, built)


def build_stages(baseline, built):
    """The benchmark `phases` replays, which only main's side needs."""
    compiled = subprocess.run(
        ["cargo", "build", "--locked", "--release", "-p", "catallax-features",
         "--bench", "rebuild", "--message-format=json"],
        cwd=baseline, stdout=subprocess.PIPE, text=True, check=True)
    (built / "rebuild.jsonl").write_text(compiled.stdout)
    artifacts = [json.loads(line) for line in compiled.stdout.splitlines()]
    executables = [item["executable"] for item in artifacts
                   if item.get("reason") == "compiler-artifact"
                   and item["target"]["name"] == "rebuild" and item.get("executable")]
    assert len(executables) == 1, "expected one rebuild benchmark executable"
    shutil.copy(executables[0], built / "rebuild")


def without_clock(value):
    if isinstance(value, dict):
        return {k: without_clock(v) for k, v in value.items() if k != "wall_ms"}
    if isinstance(value, list):
        return [without_clock(v) for v in value]
    return value


def call_answer(call):
    value = without_clock(call)
    if value["work"] is not None:
        value["work"].pop("used")
    if value.get("operation_log") is not None:
        # Gate request work separately; dispatch counts and cumulative per-step
        # prefixes are diagnostics, not answers or certificates.
        for operation in value["operation_log"]["operations"]:
            operation.pop("work")
            operation.pop("decisions")
    return value


def accepted_work(value, where):
    if type(value) is not int or value < 0:
        raise ValueError(f"accepted work must be a nonnegative integer: {value!r}: {where}")
    return value


def read_native_work(path, reference_work=None):
    work = accepted_work(int(path.read_text()), path)
    if reference_work is not None:
        assert work <= reference_work, \
            f"accepted work rose from {reference_work} to {work}: {path}"
    return work


def repeats(reference, dest, files):
    """One revision gives one answer: every byte again, for no more work."""
    for name in files:
        assert (reference / name).read_bytes() == (dest / name).read_bytes(), \
            f"exact answer changed between runs of one revision: {dest / name}"
    return read_native_work(dest / "work.txt", read_native_work(reference / "work.txt"))


def compare_calls(left, right, where):
    def groups(calls):
        answers = defaultdict(list)
        for call in calls:
            cost = None if call["work"] is None else accepted_work(call["work"]["used"], where)
            answers[json.dumps(call_answer(call), sort_keys=True)].append(cost)
        return answers
    base, head = groups(left), groups(right)
    assert base.keys() == head.keys(), f"operation answers, marks or refusals changed: {where}"
    for answer, before in base.items():
        after = head[answer]
        assert len(before) == len(after), f"operation multiplicity changed: {where}"
        if before[0] is None:
            continue
        before, after = sorted(before), sorted(after)
        assert all(b <= a for a, b in zip(before, after)), \
            f"accepted call work rose from {before} to {after}: {where}"
    print(json.dumps(dict(comparison=str(where),
                          base_work=sum(c["work"]["used"] for c in left
                                        if c["work"] is not None and not c.get("nested", False)),
                          head_work=sum(c["work"]["used"] for c in right
                                        if c["work"] is not None and not c.get("nested", False)),
                          unmeasured_calls=sum(c["work"] is None for c in right),
                          matched_calls=len(right))), flush=True)


def compare_work(left, right):
    for name in ("kernel.json", "display.kernel.json", "view.kernel.json", "measurement.kernel.json"):
        a, b = left / name, right / name
        assert a.exists() == b.exists(), f"missing operation evidence: {a}, {b}"
        if a.exists():
            observed = [json.loads(path.read_text()) for path in (a, b)]
            foreground = [[call for call in value["calls"] if call["on_capture_thread"]]
                          for value in observed]
            for value, calls in zip(observed, foreground):
                value["calls"] = [call_answer(call) for call in calls]
            assert without_clock(observed[0]) == without_clock(observed[1]), \
                f"foreground questions, answers, marks or certificates changed: {a}, {b}"
            compare_calls(*foreground, b)


def capture_scene(root):
    commands = root / "commands"
    images = {path.parent.name: path.read_bytes() for path in commands.glob("*/viewport.png")}
    meshes = {path.parent.name: path.read_bytes() for path in commands.glob("*/viewport.mesh.json")}
    assert images and images.keys() == meshes.keys(), f"missing live mesh or image: {root}"
    for step, mesh in meshes.items():
        assert mesh and images[step], f"empty viewport capture: {root}/{step}"
    return images, meshes


def observe_mesh(mesh, probe):
    positions, indices = mesh["positions"], mesh["indices"]
    if isinstance(probe, int):
        values = [positions[i][probe] for i in indices]
        return min(values), max(values)

    x, y = probe

    def side(a, b):
        return (b[0] - a[0]) * (y - a[1]) - (b[1] - a[1]) * (x - a[0])

    top = None
    vertices = (positions[i] for i in indices)
    for a, b, c in zip(vertices, vertices, vertices, strict=True):
        area = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
        weights = side(b, c), side(c, a), side(a, b)
        if area and all(w / area >= -1e-12 for w in weights):
            z = sum(w * p[2] for w, p in zip(weights, (a, b, c))) / area
            top = z if top is None else max(top, z)
    assert top is not None, f"no live surface at {(x, y)}"
    return (top,)


def compare_display(baseline, candidate, probes, targets):
    """Validate the post-edit viewport once; later repetitions must match it.

    Returns the steps whose live mesh moved, each proved against its recipe
    below, and the grades of what else moved on screen.
    """
    assert baseline.name == candidate.name
    (base_images, base_meshes), (head_images, head_meshes) = map(capture_scene, (baseline, candidate))
    assert base_meshes.keys() == head_meshes.keys(), f"missing viewport capture: {candidate}"
    def geometry(data):
        return [(m["positions"], m["indices"]) for m in data["meshes"]]

    changed, rows = set(), []
    for step in base_meshes:
        if base_meshes[step] == head_meshes[step]:
            continue
        before, after = (json.loads(meshes[step]) for meshes in (base_meshes, head_meshes))
        assert before["params"] == after["params"], f"viewport controls changed: {candidate}/{step}"
        part = f"edit/{candidate.name}/{step}"
        if bool(before["provisional"]) != bool(after["provisional"]):
            rows.append(grade.row(part, "worse", "no longer shows a preview") if before["provisional"]
                        else grade.row(part, "better", "now shows a preview"))
        elif before["provisional"] != after["provisional"]:
            rows.append(grade.row(part, "changed", "another preview mesh"))
        if geometry(before) != geometry(after):
            changed.add(step)
            rows.append(grade.row(part, "changed", "another live mesh, proved against its recipe"))
    # The unchanged scenes are the renderer's controls: one mesh under one
    # camera must give one picture. A scene that moved is proved instead.
    for step in base_images.keys() - changed:
        assert base_images[step] == head_images[step], f"renderer changed for identical scene: {candidate}/{step}"
    proved = changed | {f"{s:04}" for n in targets for s in (n - 1, n)}
    for root, meshes in ((baseline, base_meshes), (candidate, head_meshes)):
        witnesses = {}
        for n in targets:
            probe, pre, post = DISPLAY_EDITS[root.name][n]
            for s, expected in ((n - 1, pre), (n, post)):
                mesh, = json.loads(meshes[f"{s:04}"])["meshes"]
                actual = observe_mesh(mesh, probe)
                assert all(abs(a - b) <= 0.001 for a, b in zip(actual, expected, strict=True)), \
                    f"wrong live edit observation at {root}/{s}: {actual} != {expected}"
                witnesses[f"{n:04}:{s:04}"] = dict(probe=probe, actual=actual, expected=expected)
        folders = [root / "commands" / step for step in sorted(proved)]
        proof = subprocess.run([str(probes[root]), *map(str, folders)], check=True,
                               text=True, stdout=subprocess.PIPE)
        (root.parent / f"{root.name}-display-proof.jsonl").write_text(proof.stdout)
        (root.parent / f"{root.name}-display-witnesses.json").write_text(json.dumps(witnesses, indent=2) + "\n")
    return changed, rows


def application_differences(comparator, left, right, pins):
    differences = []
    for difference in comparator.problems(left, right, pins):
        if re.fullmatch(r"\d{4}/command.json", difference):
            values = [json.loads(comparator.text(root / "commands" / difference, root, pins))
                      for root in (left, right)]
            # Completion delivery may cross a capture boundary. Keep the raw
            # counter, and compare actual background work over the whole run.
            for value in values:
                value["rebuild"].pop("background_meshes_rebuilt")
            if values[0] == values[1]:
                continue
        differences.append(difference)
    return differences


def kernel_calls(root):
    return [call for path in root.glob("commands/*/*kernel.json")
            for call in json.loads(path.read_text())["calls"]]


def compare_application(comparator, left, right, pins):
    for difference in application_differences(comparator, left, right, pins):
        raise AssertionError(f"application answer differences in {right}: {difference}")
    compare_calls(kernel_calls(left), kernel_calls(right), right)


# Between revisions nothing above applies: a better method may change answers.
# Each difference is graded (docs/BUILDING.md, "Replacing older methods").

CLAIMS = ("command.json", "display.json", "measurement.json", "view.json", "viewport.json")
PICTURES = ("drawing.svg", "view.svg", "viewport.png")


def grade_application(comparator, base, head, pins, audit_python):
    """One scenario in the released application, on two kernels."""
    part, commands = f"edit/{head.name}", [root / "commands" for root in (base, head)]
    differences = set(application_differences(comparator, base, head, pins))
    # A background mesh may land in the next command's log, so calls are
    # paired over the whole run, operation by operation.
    pairs = [(part, *(({"calls": sorted(without_clock(kernel_calls(root)), key=json.dumps)}, {})
                      for root in (base, head)), False)]
    rows = []
    for path in sorted({path.relative_to(root) for root in commands for path in root.glob("*/*")
                        if path.name in (*CLAIMS, *PICTURES) or path.suffix == ".step"}):
        name, sides = f"{part}/{path}", [root / path for root in commands]
        moved = {str(path), f"commands/{path}: STEP bytes differ"} & differences
        differences -= moved
        if not all(side.exists() for side in sides):
            rows.append(grade.row(name, "worse", f"no longer writes {path.name}") if sides[0].exists()
                        else grade.row(name, "better", f"now writes {path.name}"))
        elif not moved:
            rows.append(grade.row(name, "same", ""))
        elif path.name in CLAIMS:
            pairs.append((name, *((json.loads(side.read_text()), {}) for side in sides), False))
        elif path.suffix == ".step":
            pairs.append((name, *(({}, {"answer.step": side}) for side in sides), False))
        else:
            rows.append(grade.row(name, "changed", f"another picture in {path.name}"))
    rows += [grade.row(part, "changed", f"other application files: {item}") for item in sorted(differences)]
    return rows + grade.grade_answers(pairs, audit_python)


def native_answer(folder):
    """What one probe run states, with its work, and the files it wrote."""
    claims = json.loads((folder / "claims.json").read_text())
    return ({**claims, "work": {"used": read_native_work(folder / "work.txt")}},
            {name: folder / name for name in OUTPUTS})


def grade_native(part, base, head, audit_python):
    return grade.grade_answers([(part, native_answer(base), native_answer(head), False)], audit_python)


def judge_revisions(rows, baseline, candidate, title):
    """Print the table; fail on a wrong answer or a loss the change does not explain."""
    accepted = grade.accepted(*((root / grade.TRADE_OFFS).read_text()
                                if (root / grade.TRADE_OFFS).exists() else None
                                for root in (candidate, baseline)))
    errors = grade.report(rows, accepted, title)
    assert not errors, "\n".join(errors)


def run(args):
    args.out.mkdir(parents=True)
    # The released source as the builds compiled it; the date check reads it.
    prepare(args.app, int(os.environ["SOURCE_DATE_EPOCH"]))
    core = min(os.sched_getaffinity(0))
    os.sched_setaffinity(0, {core})
    comparator = load(args.app / "ci/compare-scenario-bundles.py", "compare_bundles")
    pins = os.environ["BASE_SHA"], os.environ["HEAD_SHA"]
    samples, references, native_references = [], {}, {}
    display_runs, verified_display, graded = {}, {}, []
    scenarios = args.out / "inputs"
    scenarios.mkdir()
    for name, targets in TARGETS.items():
        assert targets.keys() == DISPLAY_EDITS[name].keys(), f"missing live edit witness: {name}"
        source = json.loads((args.app / f"ci/scenarios/{name}.json").read_text())
        for number, tool in targets.items():
            assert source["steps"][number - 1]["tool"] == tool, f"wrong edit target: {name} {number}"
        source["steps"] = source["steps"][:max(targets)]
        # File-export acceptance is outside the timed clicks and belongs to the
        # existing application suite. Keep every command, view and measurement.
        for step in source["steps"]:
            step.pop("checked_step_export", None)
            step.pop("drawing", None)
        (scenarios / f"{name}.json").write_text(json.dumps(source, indent=2) + "\n")
    for pair in range(MEASURED_PAIRS + 1):
        order = ["baseline", "candidate"] if pair % 2 == 0 else ["candidate", "baseline"]
        for revision in order:
            built = args.built / revision
            pin(args.app, pins[revision == "candidate"])
            for name, targets in TARGETS.items():
                dest = args.out / f"{pair}-{revision}" / name
                load_before = os.getloadavg()
                command = [sys.executable, str(args.app / "ci/run-scenarios.py"),
                           str(scenarios / f"{name}.json"), "--out", str(dest),
                           "--soliddraft", str(built / "soliddraft"),
                           "--catallax-verify", str(built / "catallax-verify")]
                dest.parent.mkdir(exist_ok=True)
                env = {**os.environ, "CATALLAX_EDIT_DISPLAY_EVIDENCE": "1",
                       "CATALLAX_THREADS": "4" if pair == 0 else "1"}
                with (dest.parent / f"{name}.log").open("w") as log:
                    result = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, env=env)
                assert result.returncode == 0, f"scenario failed: {dest.parent / (name + '.log')}"
                report = json.loads((dest / "result.json").read_text())
                assert report["pass"], f"incomplete or failed scenario: {dest}"
                key = name, revision
                if pair == 0:
                    display_runs[key] = dest
                    if revision == "candidate":
                        base = display_runs[name, "baseline"]
                        probes = {out: args.built / side / "edit_display"
                                  for out, side in ((base, "baseline"), (dest, "candidate"))}
                        changes, moved = compare_display(base, dest, probes, targets)
                        graded += moved
                        verified_display[name] = changes
                        print(f"verified {name} display changes: {', '.join(sorted(changes))}", flush=True)
                else:
                    assert capture_scene(display_runs[key]) == capture_scene(dest), \
                        f"live meshes or renderer differ across thread counts: {dest}"
                # Every sample of one revision repeats its first one exactly.
                if key in references:
                    compare_application(comparator, references[key], dest, pins)
                else:
                    references[key] = dest
                for number in targets:
                    folder = dest / "commands" / f"{number:04}"
                    compare_work(references[name, revision] / "commands" / f"{number:04}", folder)
                    step = report["steps"][number - 1]
                    timing = step["timing"]
                    calls = []
                    for log_name in ("kernel.json", "display.kernel.json"):
                        calls.extend(json.loads((folder / log_name).read_text())["calls"])
                    foreground = [c for c in calls if c["on_capture_thread"] and not c.get("nested", False)]
                    native = json.loads((folder / "kernel.json").read_text())["questions"][-1]["problem"]
                    assert native["format"].startswith("catallax-recipe/")
                    proof = dest.parent / "native" / name / f"{number:04}"
                    proof.mkdir(parents=True)
                    native_input = proof / "native.json"
                    native_input.write_text(json.dumps(native, indent=2) + "\n")
                    captured = subprocess.run([str(built / "edit_answer"),
                                               str(native_input), str(proof)],
                                              text=True, capture_output=True, check=True)
                    (proof / "timing.json").write_text(captured.stdout)
                    key = name, number
                    reference = native_references.setdefault((key, revision), proof)
                    work = repeats(reference, proof, FILES)
                    row = dict(pair=pair, warmup=pair == 0, revision=revision, scenario=name, step=number,
                               tool=step["tool"], click_ms=timing["elapsed_ms"], split_ms=timing["split_ms"],
                               kernel_ms=sum(c["wall_ms"] for c in foreground),
                               work=timing["work"], certified=json.loads(captured.stdout),
                               base_work=read_native_work(native_references[key, "baseline"] / "work.txt"),
                               head_work=work if revision == "candidate" else None,
                               accepted_work=work,
                               answer_sha256={name: hashlib.sha256((proof / name).read_bytes()).hexdigest() for name in FILES},
                               load_before=load_before, load_after=os.getloadavg())
                    samples.append(row)
                    print(json.dumps(row), flush=True)
                (args.out / "samples.json").write_text(json.dumps(samples, indent=2) + "\n")
    for name, targets in TARGETS.items():
        graded += grade_application(comparator, references[name, "baseline"], references[name, "candidate"],
                                    pins, args.audit_python)
        for number in targets:
            graded += grade_native(f"edit/{name}/{number}", *(native_references[(name, number), revision]
                                                              for revision in ("baseline", "candidate")),
                                   args.audit_python)
    medians = []
    for name, targets in TARGETS.items():
        for number in targets:
            for revision in ("baseline", "candidate"):
                rows = [s for s in samples if s["scenario"] == name and s["step"] == number
                        and s["revision"] == revision and not s["warmup"]]
                medians.append(dict(scenario=name, step=number, revision=revision,
                                    click_ms=statistics.median(s["click_ms"] for s in rows),
                                    kernel_ms=statistics.median(s["kernel_ms"] for s in rows),
                                    application_ms=statistics.median(s["click_ms"] - s["kernel_ms"] for s in rows),
                                    split_ms={phase: statistics.median(s["split_ms"][phase] for s in rows)
                                              for phase in ("edit", "display", "measurement")},
                                    certified_build_ms=statistics.median(s["certified"]["timing"]["build_ms"] for s in rows),
                                    certified_display_ms=statistics.median(s["certified"]["timing"]["display_ms"] for s in rows)))
    report = dict(base=pins[0], head=pins[1], soliddraft=released_commit(args.app),
                  core=core, measured_pairs=MEASURED_PAIRS,
                  binary_sha256={r: hashlib.sha256((args.built / r / "soliddraft").read_bytes()).hexdigest()
                                            for r in ("baseline", "candidate")},
                  comparison=("each revision repeats itself exactly; differences between revisions "
                              "are graded and every loss explained; live meshes checked against their "
                              "edited references"),
                  grades=[row for row in graded if row["grade"] != "same"],
                  changed_viewports={name: sorted(steps) for name, steps in verified_display.items()},
                  medians=medians, samples=samples)
    (args.out / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))
    judge_revisions(graded, args.baseline, args.candidate, "Edit answers against main")


def phases(args):
    root = args.out / "boolean-phases"
    root.mkdir()
    shutil.copyfile(args.built / "baseline/rebuild.jsonl", root / "build.jsonl")
    binary = args.built / "baseline/rebuild"
    core = min(os.sched_getaffinity(0))
    os.sched_setaffinity(0, {core})
    stages = ("intersect", "imprint", "classify", "keep", "sew")
    samples, medians = [], []
    for name, targets in TARGETS.items():
        for number in targets:
            source = args.out / "0-baseline/native" / name / f"{number:04}/native.json"
            expected = {step["id"] for step in json.loads(source.read_text())["steps"]
                        if step["op"] == "boolean"}
            reference = None
            case = []
            for repetition in range(4):
                dest = root / name / f"{number:04}" / str(repetition)
                dest.mkdir(parents=True)
                load_before = os.getloadavg()
                process = subprocess.run(
                    [str(binary), "--input", str(source), "--repeat", "1", "--stages",
                     "--step-output", str(dest / "answer.step")],
                    stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
                load_after = os.getloadavg()
                (dest / "stdout.jsonl").write_text(process.stdout)
                (dest / "stderr.txt").write_text(process.stderr)
                process.check_returncode()
                records = [json.loads(line) for line in process.stdout.splitlines()]
                rows = [row for row in records if "stage" in row]
                assert Counter((row["step"], row["stage"]) for row in rows) == Counter(
                    (step, stage) for step in expected for stage in stages), \
                    f"missing Boolean phase evidence: {dest}"
                normalized = without_clock(rows)
                if reference is None:
                    reference = normalized
                assert normalized == reference, f"phase decisions or work varied: {dest}"
                assert (dest / "answer.step").read_bytes() == \
                    (source.parent / "answer.step").read_bytes(), \
                    f"phase benchmark's complete build changed STEP bytes: {dest}"
                row = dict(scenario=name, step=number, repetition=repetition,
                           warmup=repetition == 0, load_before=load_before, load_after=load_after,
                           stages_ms={stage: sum(value["wall_ms"] for value in rows
                                                 if value["stage"] == stage) for stage in stages},
                           operations=rows)
                samples.append(row)
                if repetition:
                    case.append(row)
            medians.append(dict(
                scenario=name, step=number,
                stages_ms={stage: statistics.median(row["stages_ms"][stage] for row in case)
                           for stage in stages},
                operations=[dict(
                    step=step,
                    stages_ms={stage: statistics.median(
                        value["wall_ms"] for row in case for value in row["operations"]
                        if value["step"] == step and value["stage"] == stage) for stage in stages})
                    for step in sorted(expected)]))
    report = dict(
        base=os.environ["BASE_SHA"], core=core,
        binary_sha256=hashlib.sha256(binary.read_bytes()).hexdigest(),
        measured_repetitions=3,
        scope="Independent native prefix phase replay with the existing benchmark's raw scope; "
              "not an application click or its aggregate work scope",
        medians=medians, samples=samples)
    (root / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


def check_profile_answer(source, dest):
    for name in (*FILES, "stats.txt", "work.txt"):
        assert (dest / "answer" / name).read_bytes() == (source.parent / name).read_bytes(), \
            f"profiling changed an exact answer, certificate, statistic or work: {dest} {name}"


def find_perf(tools=Path("/usr/lib/linux-tools"), which=shutil.which):
    # Ubuntu 24.04 installs perf per kernel under /usr/lib/linux-tools, and its
    # /usr/bin/perf is a wrapper that needs a package matching the hosted VM's
    # exact kernel, so prefer the installed tool there. From 26.04 the
    # linux-perf package installs the real tool as /usr/bin/perf instead.
    for path in sorted(tools.glob("*/perf")):
        if path.is_file():
            return path
    found = which("perf")
    if found is None:
        raise SystemExit(f"no perf under {tools}/*/perf or on PATH: install "
                         "linux-tools-generic (Ubuntu 24.04) or linux-perf (26.04)")
    return Path(found)


def capture_cpu_profile(binary, source, dest):
    perf = find_perf()
    dest.mkdir(parents=True)
    shutil.copyfile(binary, dest / "edit_answer")
    metadata = dict(tool=str(perf), version=subprocess.check_output(
        [str(perf), "--version"], text=True).strip(), frequency=997, stack_bytes=16384,
        metric="Sampled user CPU-clock periods; not instrumented elapsed time",
        core=min(os.sched_getaffinity(0)), load_average=os.getloadavg())
    metadata["inline_expansion"] = False
    metadata.update(required_captures=5, max_attempts_per_capture=5,
                    captures=[], discarded_captures=[])
    # Raw stacks contain process memory: never inherit runner credentials.
    profile_env = dict(PATH=os.defpath, LANG="C.UTF-8", HOME=str(dest),
                       DEBUGINFOD_URLS="")
    for repetition in range(metadata["required_captures"]):
        for attempt in range(metadata["max_attempts_per_capture"]):
            capture = dest / str(repetition)
            capture.mkdir()
            print(f"CPU capture {repetition}, attempt {attempt}: recording native probe", flush=True)
            with (capture / "probe.stdout").open("w") as stdout, \
                    (capture / "record.log").open("w") as stderr:
                subprocess.run([str(perf), "record", "--no-buildid-cache", "-e", "cpu-clock:u",
                                "-F", "997", "--call-graph", "dwarf,16384",
                                "-o", str(capture / "perf.data"), "--",
                                str(binary), str(source), str(capture / "answer")],
                               stdout=stdout, stderr=stderr, check=True, env=profile_env)
            print(f"CPU capture {repetition}: resolving DWARF call chains", flush=True)
            with (capture / "stacks.txt").open("w") as stdout, \
                    (capture / "decode.log").open("w") as stderr:
                subprocess.run([str(perf), "script", "--demangle", "--no-inline",
                                "--ns", "-F", "+period", "-i", str(capture / "perf.data")],
                               stdout=stdout, stderr=stderr, check=True, env=profile_env)
            # Every attempt must preserve the exact answer, even if sampling
            # misses the short Boolean phase. Retain those raw captures too.
            check_profile_answer(source, capture)
            if "catallax_boolean" in (capture / "stacks.txt").read_text():
                metadata["captures"].append(dict(capture=repetition, attempts=attempt + 1))
                (dest / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
                break
            discarded = dest / "unresolved" / f"{repetition}-{attempt}"
            discarded.parent.mkdir(exist_ok=True)
            capture.rename(discarded)
            metadata["discarded_captures"].append(str(discarded.relative_to(dest)))
            (dest / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
            print(f"CPU capture {repetition}: no resolved Boolean frames; recapturing", flush=True)
        else:
            raise AssertionError("CPU samples did not resolve Boolean call stacks after "
                                 f"{metadata['max_attempts_per_capture']} attempts for capture {repetition}")


def capture_profile(binary, source, dest, options=()):
    dest.mkdir(parents=True)
    with (dest / "instrumented.stdout").open("w") as stdout, \
            (dest / "callgrind.log").open("w") as stderr:
        subprocess.run(["valgrind", "--tool=callgrind", "--error-exitcode=1", *options,
                        f"--callgrind-out-file={dest / 'callgrind.out'}",
                        str(binary), str(source), str(dest / "answer")],
                       stdout=stdout, stderr=stderr, check=True)
    with (dest / "inclusive.txt").open("w") as stdout:
        subprocess.run(["callgrind_annotate", "--inclusive=yes", "--tree=both",
                        "--auto=no", "--threshold=99", str(dest / "callgrind.out")],
                       stdout=stdout, check=True)
    check_profile_answer(source, dest)


def profile(args):
    os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
    binary = args.built / "baseline/edit_answer"
    metadata = dict(binary_sha256=hashlib.sha256(binary.read_bytes()).hexdigest(),
                    valgrind=subprocess.check_output(["valgrind", "--version"], text=True).strip(),
                    metric="Callgrind instruction costs, not wall-time measurements")
    for name, targets in TARGETS.items():
        for number in targets:
            source = args.out / "0-baseline/native" / name / f"{number:04}/native.json"
            capture_profile(binary, source, args.out / "profiles" / name / f"{number:04}")
            if name == "bracket" and number == 27:
                functions = ("catallax_boolean::graph::section",
                             "catallax_boolean::graph::carrier_hits",
                             "catallax_boolean::imprinting::imprint")
                capture_profile(
                    binary, source, args.out / "profiles/non-carrier/bracket/0027",
                    ["--collect-atstart=no",
                     *(f"--toggle-collect={function}" for function in functions)])
                metadata["non_carrier"] = dict(
                    included=[functions[0], functions[2]], excluded=[functions[1]],
                    scope="Rest of intersect plus imprint; carrier collection toggles off/on")
                capture_cpu_profile(binary, source, args.out / "profiles/cpu/bracket/0027")
            metadata.setdefault("inputs", []).append(dict(
                scenario=name, step=number, sha256=hashlib.sha256(source.read_bytes()).hexdigest()))
    (args.out / "profiles/metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("build", "run", "phases", "profile"))
    for name in ("app", "baseline", "candidate", "built", "out"):
        parser.add_argument("--" + name, type=lambda value: Path(value).resolve(),
                            required=name != "out")
    parser.add_argument("--revision", choices=("baseline", "candidate"), help="build: which side")
    parser.add_argument("--audit-python", help="run: a Python with cadquery-ocp, to check changed STEP files")
    arguments = parser.parse_args()
    if arguments.mode == "run" and not arguments.audit_python:
        parser.error("run requires --audit-python")
    if arguments.mode == "build" and not arguments.revision:
        parser.error("build requires --revision")
    if arguments.mode != "build" and not arguments.out:
        parser.error(f"{arguments.mode} requires --out")
    {"build": build, "run": run, "phases": phases, "profile": profile}[arguments.mode](arguments)
