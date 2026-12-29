"""Check saved views and source patches against AP242 Edition 1 rules.

crates/catallax-step/TESTS.md lists the named deviations for views and exports.
The source patch fixtures must pass every rule.
"""

import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

VIEW_DEVIATIONS = ("draughting_model_items_constraint", "annotation_occurrence.wr1")
EXPORT_DEVIATIONS = (
    "definitional_representation.wr1",
    "valid_product_and_manufacturing_information_view_contexts.wr10",
    "valid_product_and_manufacturing_information_view_contexts.wr11",
)


def validate(path, directory, classpath, *, excluded_rules=()):
    log = directory / f"{path.stem}.log"
    (directory / "excluded-rules.txt").write_text("".join(f"{rule}\n" for rule in excluded_rules))
    subprocess.run(
        ["java", f"-Djsdai.properties={directory}", "-cp", classpath,
         "jsdai.util.Validate", str(path), "-stdout", str(log)],
        cwd=directory,
        check=True,
    )
    text = log.read_text()
    counts = []
    for label in ("erroneous instances", "violated global rules", "violated uniqueness rules"):
        results = re.findall(rf"^count of {label}:\s*(\d+)\s*$", text, re.MULTILINE)
        if not results:
            raise AssertionError(f"{path.name}: missing validator result for {label}\n{text}")
        counts.append(sum(map(int, results)))
    global_rules = re.findall(r'^count of global rules in schema instance .*?:\s*(\d+)\s*$', text, re.MULTILINE)
    if not global_rules or not all(map(int, global_rules)):
        raise AssertionError(f"{path.name}: no EXPRESS global rules evaluated\n{text}")
    return counts, text


def main():
    classpath = os.environ.get("JSDAI_AP242_E1_CLASSPATH")
    if not classpath:
        raise SystemExit("JSDAI_AP242_E1_CLASSPATH must provide JSDAI Validate and the compiled AP242 Edition 1 schema")
    classpath = os.pathsep.join(str(Path(entry).absolute()) for entry in classpath.split(os.pathsep))
    root = Path(__file__).resolve().parents[2]
    target = root / "target"
    target.mkdir(exist_ok=True)
    with TemporaryDirectory(prefix="ap242-views-", dir=target) as temp:
        directory = Path(temp)
        repos = directory / "repositories"
        repos.mkdir()
        (directory / "jsdai.properties").write_text(
            f"repositories={repos.as_posix()}\n"
            f"excluded_rules={(directory / 'excluded-rules.txt').as_posix()}\n"
        )
        for package, test, case in (
            ("catallax-step", "pmi", "saved_views_write_their_callouts_and_read_back"),
            ("catallax-import", "assembly_step", "a_leaf_datum_target_round_trips_through_assembly_discovery"),
            ("catallax-import", "pmi_patch", "a_tolerance_value_changes_its_own_records_only"),
        ):
            subprocess.run(
                ["cargo", "test", "--locked", "-p", package, "--test", "suite", f"{test}::{case}", "--", "--exact"],
                cwd=root, env=dict(os.environ, CATALLAX_PMI_OUT=str(directory)), check=True,
            )
        graphical = root / "crates/catallax-step/tests/fixtures/graphical-only-pmi.step"
        invalid = directory / "unlinked-camera.step"
        invalid.write_text("\n".join(line for line in graphical.read_text().splitlines()
                                     if "=ITEM_DEFINED_TRANSFORMATION(" not in line) + "\n")
        counts, log = validate(invalid, directory, classpath)
        if not any(counts) or 'violation of where rule "wr1" in entity "camera_model"' not in log.lower():
            raise AssertionError(f"validator missed the deliberately unlinked camera\n{log}")
        view_exports = (
            directory / "c4c-bore-view.step",
            directory / "c4c-top-view.step",
            directory / "c4c-saved-views.step",
            directory / "c4c-assembly-views.step",
        )
        patch_artifacts = (
            directory / "c4d-source.step",
            directory / "c4d-flatness-0.02.step",
        )
        for artifact in (graphical, *view_exports, *patch_artifacts):
            if "{ 1 0 10303 442 1 1 4 }" not in artifact.read_text().split("\nDATA;\n", 1)[0]:
                raise AssertionError(f"{artifact.name}: expected AP242 Edition 1")
            exclusions = ()
            if artifact == graphical:
                exclusions = VIEW_DEVIATIONS
            elif artifact in view_exports:
                exclusions = VIEW_DEVIATIONS + EXPORT_DEVIATIONS
            counts, log = validate(artifact, directory, classpath, excluded_rules=exclusions)
            if any(counts):
                raise AssertionError(f"{artifact.name}: EXPRESS validation failed\n{log}")


if __name__ == "__main__":
    main()
