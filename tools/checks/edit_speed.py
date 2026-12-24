#!/usr/bin/env python3
"""Pair the five released SolidDraft edits and compare their exact native answers."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction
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
FILES = ("answer.step", "answer.txt", "display.obj", "mesh.txt",
         "names.txt", "operations.txt")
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

# The STEP answer states two exact bounds: max_deviation, the file against the
# represented model, and the optional definition_deviation, the file against the
# exact definition. The definition bound is report-only metadata computed from
# the model the file was written from, so a revision that predates the field
# cannot state it. Both are normalized out of the text compared for equality
# and checked as non-increasing bounds instead; every other report byte,
# including the marks, stays under exact comparison.
RATIONAL = (rb'Rational\s*\{\s*n: Integer\(\s*(-?\d+),?\s*\),\s*'
            rb'd: Integer\(\s*(-?\d+),?\s*\),?\s*\}')
DEFINITION_FIELD = (rb'definition_deviation: (?P<value>None|Some\(\s*(?:'
                    + RATIONAL + rb'),?\s*\)),')
DEFINITION_LINE = re.compile(rb'(?m)^[ \t]*' + DEFINITION_FIELD + rb'[ \t]*\n')
DEFINITION_INLINE = re.compile(DEFINITION_FIELD + rb'[ \t]*')
DEFINITION_FIELDS = re.compile(DEFINITION_FIELD)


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


def released_commit(app):
    """The application commit the checkout stands at."""
    return subprocess.check_output(["git", "-C", str(app), "rev-parse", "HEAD"], text=True).strip()


def build(args):
    original = prepare(args.app, int(os.environ["SOURCE_DATE_EPOCH"]))
    args.binaries.mkdir(parents=True)
    env = {**os.environ, "CARGO_TARGET_DIR": str(args.binaries.parent / "edit-build")}
    for revision, root, sha in [("baseline", args.baseline, os.environ["BASE_SHA"]),
                                ("candidate", args.candidate, os.environ["HEAD_SHA"])]:
        depend_on(args.app, original, root, sha)
        subprocess.run(["cargo", "build", "--release", "-p", "soliddraft-cli", "-j", "2"],
                       cwd=args.app, env=env, check=True)
        binary = Path(env["CARGO_TARGET_DIR"]) / "release/soliddraft"
        (args.binaries / revision).write_bytes(binary.read_bytes())
        (args.binaries / revision).chmod(0o755)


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


def without_definition(report, path):
    """Split the optional definition bound from the report text.

    Returns the text with the field removed and what it stated: `False` when
    the revision predates the field, `None` when it states no bound, or the
    exact Fraction. Removing the field keeps an old revision's report
    comparable with a new revision's; the bound itself is compared separately
    so a lost or increased bound still fails.
    """
    matches = list(DEFINITION_FIELDS.finditer(report))
    if len(matches) > 1:
        raise ValueError(f"expected at most one definition deviation field: {path}")
    if not matches:
        return report, False
    match = matches[0]
    line = DEFINITION_LINE.search(report)
    if line is not None:
        text = report[:line.start()] + report[line.end():]
    else:
        inline = DEFINITION_INLINE.search(report)
        text = report[:inline.start()] + report[inline.end():]
    if match.group("value") == b"None":
        return text, None
    numerator, denominator = int(match.group(2)), int(match.group(3))
    if numerator < 0 or denominator <= 0:
        raise ValueError(f"invalid exact definition deviation bound: {path}")
    return text, Fraction(numerator, denominator)


def rounded_certificate(path):
    report, definition = without_definition(path.read_bytes(), path)
    pattern = rb'max_deviation: Rational\s*\{\s*n: Integer\(\s*(-?\d+),?\s*\),\s*d: Integer\(\s*(-?\d+),?\s*\),\s*\}'
    matches = list(re.finditer(pattern, report))
    if len(matches) != 1:
        raise ValueError(f"expected one exact STEP deviation bound: {path}")
    match = matches[0]
    numerator, denominator = map(int, match.groups())
    if numerator < 0 or denominator <= 0:
        raise ValueError(f"invalid exact STEP deviation bound: {path}")
    rest = (report[:match.start(1)] + b'<numerator>'
            + report[match.end(1):match.start(2)] + b'<denominator>'
            + report[match.end(2):])
    return rest, Fraction(numerator, denominator), definition


def compare_definition_bound(reference, candidate, where):
    """A report-only bound may be added by a newer revision and must not rise."""
    if candidate is False:
        assert reference is False, f"definition deviation field removed: {where}"
        return
    if reference is False or reference is None:
        return
    assert candidate is not None, f"definition deviation bound removed: {where}"
    assert candidate <= reference, \
        f"definition deviation increased from {reference} to {candidate}: {where}"


class DefinitionBounds:
    """The first concrete bound for each revision and answer.

    A revision that predates the definition field states `False`, and a
    revision that states the field may state no bound (`None`). Neither can
    bound a later sample, so the first concrete bound a revision states is
    latched as its reference: every later sample must then state a bound and
    must not raise it. Without this promotion an absence-first warmup would
    keep the reference at `False`/`None`, and `compare_definition_bound` would
    keep accepting later raises and removals.
    """

    def __init__(self):
        self.reference = {}

    def compare(self, answer, revision, definition, where):
        key = answer, revision
        if key not in self.reference:
            self.reference[key] = definition
            return
        reference = self.reference[key]
        if (definition is not False and definition is not None
                and (reference is False or reference is None)):
            self.reference[key] = definition
            return
        compare_definition_bound(reference, definition, where)


def compare_rounded_step(base, candidate):
    assert (base / 'answer.step').read_bytes() == (candidate / 'answer.step').read_bytes(), \
        f"STEP bytes changed: {candidate}"
    before, base_bound, base_definition = rounded_certificate(base / 'answer.txt')
    after, head_bound, head_definition = rounded_certificate(candidate / 'answer.txt')
    assert before == after, f"STEP report fields or marks changed: {candidate}"
    assert head_bound <= base_bound, \
        f"STEP deviation bound increased from {base_bound} to {head_bound}: {candidate}"
    compare_definition_bound(base_definition, head_definition, candidate)
    return head_definition


def native_certificate(proof):
    """Exact answer hashes and the report's definition bound.

    The definition bound is report-only metadata computed from the model the
    file was written from: a revision that predates the field cannot state it,
    and when both revisions state it the head must not increase it. Every other
    byte of answer.txt, including the exact report and its marks, stays hashed.
    """
    text, definition = without_definition((proof / "answer.txt").read_bytes(),
                                         proof / "answer.txt")
    answer = {name: hashlib.sha256((proof / name).read_bytes()).hexdigest()
              for name in FILES if name != "answer.txt"}
    answer["answer.txt"] = hashlib.sha256(text).hexdigest()
    return answer, definition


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
    """Validate the post-edit viewport once; later repetitions must match it."""
    assert baseline.name == candidate.name
    (base_images, base_meshes), (head_images, head_meshes) = map(capture_scene, (baseline, candidate))
    assert base_meshes.keys() == head_meshes.keys(), f"missing viewport capture: {candidate}"
    def geometry(data):
        return [(m["positions"], m["indices"]) for m in data["meshes"]]

    changed = set()
    for step in base_meshes:
        if base_meshes[step] == head_meshes[step]:
            continue
        before, after = (json.loads(meshes[step]) for meshes in (base_meshes, head_meshes))
        assert before["params"] == after["params"], f"viewport controls changed: {candidate}/{step}"
        assert before["provisional"] == after["provisional"], f"provisional scene changed: {candidate}/{step}"
        if geometry(before) != geometry(after):
            changed.add(step)
    assert "0002" in base_images.keys() - changed, "missing fixed renderer control scene"
    # The unchanged scenes are the pinned renderer controls. Their bytes must
    # match under the released renderer's fixed camera and exact viewport metadata.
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
    return changed


def application_differences(comparator, left, right, pins, verified_display=()):
    assert not verified_display or left.name == right.name, "display proof belongs to a different scenario"
    verified_images = {f"{step}/viewport.png" for step in verified_display}
    differences = []
    for difference in comparator.problems(left, right, pins):
        if difference in verified_images:
            continue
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


def compare_application(comparator, left, right, pins, *, verified_display=()):
    for difference in application_differences(comparator, left, right, pins, verified_display):
        raise AssertionError(f"application answer differences in {right}: {difference}")
    compare_calls(kernel_calls(left), kernel_calls(right), right)


# Between revisions nothing above applies: a better method may change answers.
# Each difference is graded (docs/BUILDING.md, "Replacing older methods").

def grade_calls(part, left, right):
    """Refusals and work between two revisions' operation calls."""
    def refused(calls):
        return sum(call.get("status") != "answered" for call in calls)

    def used(calls):
        return sum(accepted_work(call["work"]["used"], part) for call in calls
                   if call["work"] is not None and not call.get("nested", False))

    def answers(calls):
        return sorted(json.dumps(call_answer(call), sort_keys=True) for call in calls)

    rows = []
    if refused(right) > refused(left):
        rows.append(grade.row(part, "worse", "an operation now refuses"))
    if used(right) > used(left):
        rows.append(grade.row(part, "worse", "more accepted work"))
    elif used(right) < used(left):
        rows.append(grade.row(part, "better", "less accepted work"))
    if answers(left) != answers(right):
        rows.append(grade.row(part, "changed", "operation answers differ"))
    return rows


def grade_definition(part, base, head):
    try:
        compare_definition_bound(base, head, part)
    except AssertionError:
        return [grade.row(part, "worse", "definition bound lost or larger")]
    return []


def grade_step(part, base, head, audit_python):
    """A changed STEP file must still be a valid shape."""
    if base.read_bytes() == head.read_bytes():
        return []
    checker = Path(__file__).with_name("raw_step.py")
    valid = subprocess.run([audit_python, "-B", str(checker), "--valid", str(head)]).returncode == 0
    return [grade.row(part, "changed", "STEP bytes differ") if valid
            else grade.row(part, "wrong", "the changed STEP file is not a valid solid")]


def grade_work(part, base, head):
    if head > base:
        return [grade.row(part, "worse", "more accepted work")]
    return [grade.row(part, "better", "less accepted work")] if head < base else []


def grade_rounded_step(base, head, audit_python):
    """The rounded STEP probe's two revisions, each already self-consistent."""
    part = "rounded-step/P3"
    old, old_bound, old_definition = rounded_certificate(base / "answer.txt")
    new, new_bound, new_definition = rounded_certificate(head / "answer.txt")
    rows = grade_step(part, base / "answer.step", head / "answer.step", audit_python)
    if old != new:
        rows.append(grade.row(part, "changed", "STEP report fields or marks differ"))
    if new_bound > old_bound:
        rows.append(grade.row(part, "worse", "larger STEP deviation bound"))
    elif new_bound < old_bound:
        rows.append(grade.row(part, "better", "smaller STEP deviation bound"))
    rows += grade_definition(part, old_definition, new_definition)
    rows += grade_work(part, read_native_work(base / "work.txt"), read_native_work(head / "work.txt"))
    return rows or [grade.row(part, "same", "")]


def grade_native(part, base, head, audit_python):
    """One edited recipe's exact answer, certificate and work."""
    (old, old_definition), (new, new_definition) = native_certificate(base), native_certificate(head)
    differing = sorted(name for name in old if old[name] != new[name] and name != "answer.step")
    rows = grade_step(part, base / "answer.step", head / "answer.step", audit_python)
    if differing:
        rows.append(grade.row(part, "changed", "differs in " + ", ".join(differing)))
    rows += grade_definition(part, old_definition, new_definition)
    rows += grade_work(part, read_native_work(base / "work.txt"), read_native_work(head / "work.txt"))
    return rows or [grade.row(part, "same", "")]


def judge_revisions(rows, baseline, candidate, title):
    """Print the table; fail on a wrong answer or a loss the change does not explain."""
    accepted = grade.new_entries(*((root / grade.TRADE_OFFS).read_text()
                                   if (root / grade.TRADE_OFFS).exists() else None
                                   for root in (candidate, baseline)))
    errors = grade.report(rows, accepted, title)
    assert not errors, "\n".join(errors)


def run(args):
    args.out.mkdir(parents=True)
    core = min(os.sched_getaffinity(0))
    os.sched_setaffinity(0, {core})
    comparator = load(args.app / "ci/compare-scenario-bundles.py", "compare_bundles")
    pins = os.environ["BASE_SHA"], os.environ["HEAD_SHA"]
    samples, references, native_references = [], {}, {}
    native_proofs = {}
    display_runs, verified_display = {}, {}
    definition_bounds = DefinitionBounds()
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
            sha = pins[revision == "candidate"]
            root = args.baseline if revision == "baseline" else args.candidate
            pin(args.app, sha)
            for name, targets in TARGETS.items():
                dest = args.out / f"{pair}-{revision}" / name
                load_before = os.getloadavg()
                command = [sys.executable, str(args.app / "ci/run-scenarios.py"),
                           str(scenarios / f"{name}.json"), "--out", str(dest),
                           "--soliddraft", str(args.binaries / revision),
                           "--catallax-verify", str(root / "target/release/catallax-verify")]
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
                        probes = {out: kernel / "target/release/examples/edit_display"
                                  for out, kernel in ((base, args.baseline), (dest, args.candidate))}
                        changes = compare_display(base, dest, probes, targets)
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
                    captured = subprocess.run([str(root / "target/release/examples/edit_answer"),
                                               str(native_input), str(proof)],
                                              text=True, capture_output=True, check=True)
                    (proof / "timing.json").write_text(captured.stdout)
                    key = name, number
                    answer, definition = native_certificate(proof)
                    work = read_native_work(proof / "work.txt")
                    if (key, revision) not in native_references:
                        native_references[key, revision] = dict(answer=answer, work=work,
                                                                definition=definition)
                        native_proofs[key, revision] = proof
                    reference = native_references[key, revision]
                    assert answer == reference["answer"], f"exact answer/certificate changed: {proof}"
                    compare_definition_bound(reference["definition"], definition, proof)
                    definition_bounds.compare(key, revision, definition, proof)
                    assert work <= reference["work"], \
                        f"accepted native work rose from {reference['work']} to {work}: {proof}"
                    row = dict(pair=pair, warmup=pair == 0, revision=revision, scenario=name, step=number,
                               tool=step["tool"], click_ms=timing["elapsed_ms"], split_ms=timing["split_ms"],
                               kernel_ms=sum(c["wall_ms"] for c in foreground),
                               work=timing["work"], certified=json.loads(captured.stdout),
                               base_work=native_references[key, "baseline"]["work"],
                               head_work=work if revision == "candidate" else None,
                               accepted_work=work,
                               answer_sha256=answer, load_before=load_before, load_after=os.getloadavg())
                    samples.append(row)
                    print(json.dumps(row), flush=True)
                (args.out / "samples.json").write_text(json.dumps(samples, indent=2) + "\n")
    graded = []
    for name, targets in TARGETS.items():
        base, head = references[name, "baseline"], references[name, "candidate"]
        differences = application_differences(comparator, base, head, pins, verified_display[name])
        graded += [grade.row(f"edit/{name}/{difference}", "changed", "application answers differ")
                 for difference in differences]
        graded += grade_calls(f"edit/{name}", kernel_calls(base), kernel_calls(head))
        for number in targets:
            graded += grade_native(f"edit/{name}/{number}", native_proofs[(name, number), "baseline"],
                                 native_proofs[(name, number), "candidate"], args.audit_python)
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
                  binary_sha256={r: hashlib.sha256((args.binaries / r).read_bytes()).hexdigest()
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
    compiled = subprocess.run(
        ["cargo", "build", "--locked", "--release", "-p", "catallax-features",
         "--bench", "rebuild", "--message-format=json", "-j", "2"],
        cwd=args.baseline, stdout=subprocess.PIPE, text=True, check=True)
    (root / "build.jsonl").write_text(compiled.stdout)
    artifacts = [json.loads(line) for line in compiled.stdout.splitlines()]
    executables = [item["executable"] for item in artifacts
                   if item.get("reason") == "compiler-artifact"
                   and item["target"]["name"] == "rebuild" and item.get("executable")]
    assert len(executables) == 1, "expected one rebuild benchmark executable"
    binary = Path(executables[0])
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
    binary = args.baseline / "target/release/examples/edit_answer"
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
    for name in ("app", "baseline", "candidate", "binaries", "out"):
        parser.add_argument("--" + name, type=lambda value: Path(value).resolve(), required=True)
    parser.add_argument("--audit-python", help="run: a Python with cadquery-ocp, to check changed STEP files")
    arguments = parser.parse_args()
    if arguments.mode == "run" and not arguments.audit_python:
        parser.error("run requires --audit-python")
    {"build": build, "run": run, "phases": phases, "profile": profile}[arguments.mode](arguments)
