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
entries = json.loads((ROOT / "tools/checks/trade-offs.json").read_text())["entries"]
changed = ("".join(f"- Corrected on {len(entry['corrected_parts'])} parts. {entry['why']}\n"
                   if "corrected_parts" in entry else
                   f"- {entry['gained']} ({entry['gained_parts']} parts). Lost: {entry['lost']} "
                   f"({len(entry['lost_parts'])} parts). {entry['why']}\n" for entry in entries) + "\n"
           if entries else "No earlier answer got worse against the previous release.\n\n")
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
    + "Answers can change between releases when a better method replaces an older one.\n\n"
    + changed
    + "## Evidence and verification\n\n"
    + "Attached `replay-summary.json` grades 477 earlier cases against the previous release: what got better, what only changed and what got worse, with the reason each loss was accepted. A wrong shape or number fails the release. Candidate answers and output bytes must still agree at one, two and four workers. `target-parts.json` records this commit's target scoreboard, including refusals and checks not yet run. Neither is a claim that all CAD targets are supported.\n\n"
    + "Check downloads with `sha256sum --check SHA256SUMS` or an equivalent SHA-256 tool. The CycloneDX SBOM is `catallax-cli.cdx.xml`. Verify build provenance with `gh attestation verify FILE --repo BohnBawerick/catallax`.\n\n"
    + "## Merged pull requests\n\n"
    + args.generated.read_text()
)
