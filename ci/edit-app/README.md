# Released application source for the edits job

`soliddraft-04f45bf40c11.pack` is a git pack of SolidDraft 0.2.0 at commit
`04f45bf40c119d5387836173727a3905db094e4a`. The `edits` job in
`.github/workflows/rounded-step-speed.yml` builds that source against a pull
request's base and head and replays five edits through it.

The job used to check the commit out of SolidDraft's GitHub repository. It now
reads this pack, so it needs no other repository.

## What the pack holds

The commit, all of its trees, and the files the job reads:

- `Cargo.toml`, `Cargo.lock`, `LICENSE` and `NOTICE`
- each crate under `crates/` without its `tests/` folder
- `ci/run-scenarios.py`, `ci/compare-scenario-bundles.py` and `ci/known-over-budget.json`
- the `bracket`, `drawing` and `references` scenarios under `ci/scenarios/`

`ci/edit-app.py` names the commit and these files. Git names each object by a
hash of its content, so `unpack` either checks out the released files with
`HEAD` at that commit or fails. The released scenario runner records `HEAD` as
the application revision.

## Commands

```sh
python3 ci/edit-app.py unpack --out "$scratch/app"      # check the source out
python3 ci/edit-app.py unpack --replace --out app       # delete app first, then check out
python3 ci/edit-app.py pack --source "$soliddraft"      # rewrite the pack
```

To move the job to another SolidDraft commit, change `COMMIT` in
`ci/edit-app.py`, run `pack` from a SolidDraft checkout that has the commit and
delete the old pack. Then run
`python3 -m unittest discover -s tools/checks -p test_edit_app.py`. It checks
that the new source still has every line `tools/checks/edit_speed.py` rewrites
before a build.

## When an interface changes

The released application does not know a new enum value or field that it has to
match. A change that breaks its build brings a patch for it, in the same branch:

- `patches/YYYY-MM-DD-short-slug.patch`, with the name of its fragment in
  `docs/interface-changes/`. The fragment links to the patch.
- Make it from an unpacked application: edit the files, then
  `git -C "$scratch/app" diff > ci/edit-app/patches/NAME.patch`. Handle the new
  value there as the application should, by its own name.

Each side of the pair is built with the patches of its own kernel revision. So
main builds the application as released until the change lands, and with the patch
from then on. The patches change this measurement alone: SolidDraft makes the
same change when it moves to the new kernel. When `COMMIT` moves to an
application that has it, delete the patch and the link.

## Licence

SolidDraft is MIT licensed, copyright 2026 Zigrawbohnbawerick Pty Ltd. Its
`LICENSE` and `NOTICE` are in the pack. SolidDraft bundles the Inter typeface
under the SIL Open Font License 1.1, and the pack keeps that licence text beside
the fonts.
