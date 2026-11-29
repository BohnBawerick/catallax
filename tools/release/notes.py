#!/usr/bin/env python3
"""Add release policy and generated evidence links to GitHub's PR notes."""
import argparse
import json
from pathlib import Path

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("generated", type=Path)
parser.add_argument("out", type=Path)
parser.add_argument("--tag", required=True)
parser.add_argument("--alpha", choices=("true", "false"), required=True)
args = parser.parse_args()
label = " alpha" if args.alpha == "true" else ""
ROOT = Path(__file__).resolve().parents[2]
CHANGES = {
    "affine-step-pcurve": "STEP exports now write exact degree-one UV lines in place of fitted degree-seven curves, with the same outcome and the same or a tighter deviation bound",
    "invalid-to-valid-step": "invalid earlier STEP exports are now valid",
    "stable-last-digit": "STEP decimals changed only inside their stated accuracy",
    "same-code-refusal-stage": "refusals keep their code and stop at a different stage",
    "reviewed-refusal-change": "refusals changed their code after individual review",
}
corrections = json.loads((ROOT / "tools/release/replay-corrections.json").read_text())["corrections"]
upgrades = json.loads((ROOT / "tools/release/replay-upgrades.json").read_text())["upgrades"]
counts = {name: sum(row["class"] == name for row in corrections) for name in CHANGES}
lines = [f"- {count} of 477: {CHANGES[name]}.\n" for name, count in counts.items() if count]
if upgrades:
    lines.insert(0, f"- {len(upgrades)} of 477: earlier refusals now answer.\n")
changed = ("".join(lines) + "\nNo other earlier answer changed and no earlier answer became a refusal.\n\n"
           if lines else "None of the 477 earlier answers changed against the previous release.\n\n")
minor = args.tag.removeprefix("v").split(".")[1]
milestone = f"https://github.com/BohnBawerick/catallax/blob/{args.tag}/docs/archive/milestones/M{minor}.md"
args.out.write_text(
    f"# Catallax {args.tag}{label}\n\n"
    + ("The 0.x series is alpha.\n\n" if label else "")
    + "File formats and APIs may change between releases. Keep your source recipes and original files; do not rely on round-tripping saved kernel artifacts across versions.\n\n"
    + "macOS and Windows downloads have no developer identity signature. macOS universal executables carry only the ad-hoc signature required to run on Apple Silicon. GitHub build-provenance attestations are separate from platform code signing.\n\n"
    + "## Known limitations\n\n"
    + f"The [release qualification note]({milestone}) lists what this release does and does not cover, including known limitations.\n\n"
    + "## Changed earlier answers\n\n"
    + changed
    + "## Evidence and verification\n\n"
    + "Attached `replay-summary.json` audits 477 earlier cases against the selected baseline. Only committed, reviewed refusal upgrades, exact-fingerprint invalid-to-valid STEP corrections, affine pcurve STEP corrections, same-code refusal-stage moves and captain-reviewed refusal changes are allowed; their separate counts and approval-file hashes are recorded, and an approved difference is not byte equality. Candidate manifests and strict output bytes must still agree at one, two and four workers without exceptions. `target-parts.json` records this commit's target scoreboard, including refusals and checks not yet run. Neither is a claim that all CAD targets are supported.\n\n"
    + "Check downloads with `sha256sum --check SHA256SUMS` or an equivalent SHA-256 tool. The CycloneDX SBOM is `catallax-cli.cdx.xml`. Verify build provenance with `gh attestation verify FILE --repo BohnBawerick/catallax`.\n\n"
    + "## Merged pull requests\n\n"
    + args.generated.read_text()
)
