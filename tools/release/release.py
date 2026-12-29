#!/usr/bin/env python3
"""Check a release's evidence and prepare its files."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tomllib

ROOT = Path(__file__).resolve().parents[2]

def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha256(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read_json(path):
    return json.loads(Path(path).read_text())


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT, text=True).strip()


def check_evidence(directory, commit):
    scoreboard = read_json(directory / "target-parts.json")
    require(scoreboard["format"] == "catallax-parts/1" and scoreboard["status"] == "completed", "incomplete scoreboard")
    require(scoreboard["max_work"] == 1_000_000, "scoreboard allowance changed")
    require(all(scoreboard[key] == 0 for key in ("crashes", "comparison_disagreements", "step_failures", "edit_failures")), "scoreboard has correctness failures")
    recipes = {p.relative_to(ROOT / "parts").as_posix(): sha256(p) for p in (ROOT / "parts").rglob("*.json") if p.name != "edit-checks.json"}
    require(len(scoreboard["cases"]) == len(recipes), "incomplete target parts")
    require({row["recipe_file"]: row["sha256"] for row in scoreboard["cases"]} == recipes, "target recipes changed")
    for row in scoreboard["cases"]:
        for source in ("recipe", "field", "compare"):
            require(row[source]["manifest"]["kernel"]["commit"] == commit, "scoreboard is not from the selected commit")
        if row["recipe"]["manifest"].get("step"):
            require(row["step_check"]["status"] == "passed", "STEP import was not checked")
    print(f"Scoreboard matches {commit}: {len(recipes)} target recipes")


def previous_tag(tag):
    """The release before `tag` by version. Releases sit on their own branches, so none need be an
    ancestor of the next."""
    def version(name):
        found = re.fullmatch(r"v(\d+)\.(\d+)\.(\d+)", name)
        return tuple(map(int, found.groups())) if found else None

    earlier = [(version(name), name) for name in git("tag", "--list", "v*").splitlines() if version(name)]
    return max(((at, name) for at, name in earlier if at < version(tag)), default=(None, ""))[1]


def prepare(args):
    version = tomllib.loads((ROOT / "Cargo.toml").read_text())["workspace"]["package"]["version"]
    commit = git("rev-parse", "HEAD")
    tag = "v" + version
    if args.publish:
        require(re.fullmatch(r"v(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)", args.tag), "tag must be vX.Y.Z")
        require(args.tag == tag and version != "0.0.0", "tag must match the workspace version")
        subprocess.run(["git", "merge-base", "--is-ancestor", commit, f"origin/release/{version}"], cwd=ROOT, check=True)
        milestone = ROOT / "docs/archive/milestones" / f"M{version.split('.')[1]}.md"
        require(milestone.is_file(), "missing milestone note under docs/archive/milestones/MN.md")
    with Path(os.environ["GITHUB_OUTPUT"]).open("a") as stream:
        stream.write(f"tag={tag}\ncommit={commit}\nalpha={str(version.startswith('0.')).lower()}\n"
                     f"previous={previous_tag(tag)}\n")
    print(f"{'Release' if args.publish else 'Dry run'} {tag} at {commit}")


def checksums(directory):
    archives = {"catallax-cli-" + target + suffix for target, suffix in (
        ("x86_64-unknown-linux-gnu", ".tar.xz"), ("aarch64-unknown-linux-gnu", ".tar.xz"),
        ("x86_64-apple-darwin", ".tar.xz"), ("aarch64-apple-darwin", ".tar.xz"),
        ("universal2-apple-darwin", ".tar.xz"), ("x86_64-pc-windows-msvc", ".zip"))}
    require(archives <= {p.name for p in directory.iterdir()}, "missing platform archives")
    require((directory / "catallax-cli.cdx.xml").stat().st_size > 0, "missing SBOM")
    require((directory / "RELEASE_NOTES.md").stat().st_size > 0, "missing generated notes")
    files = sorted(p for p in directory.iterdir() if p.is_file() and p.name != "SHA256SUMS")
    (directory / "SHA256SUMS").write_text("".join(f"{sha256(p)}  {p.name}\n" for p in files))
    print(f"SHA256SUMS covers {len(files)} files; the checksum file is attested too")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    p = commands.add_parser("check-evidence")
    p.add_argument("directory", type=Path)
    p.add_argument("--commit", required=True)
    p = commands.add_parser("prepare")
    p.add_argument("--publish", action="store_true")
    p.add_argument("--tag", default="")
    p = commands.add_parser("checksums")
    p.add_argument("directory", type=Path)
    args = parser.parse_args()
    if args.command == "check-evidence":
        check_evidence(args.directory, args.commit)
    elif args.command == "prepare":
        prepare(args)
    else:
        checksums(args.directory)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, KeyError, OSError, subprocess.CalledProcessError) as error:
        sys.exit(str(error))
