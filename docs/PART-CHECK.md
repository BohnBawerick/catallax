# The check on public parts

Every batch runs one list of parts through one step of each kind, the way the
app sends it, and compares the answers with what main last gave. It exists so
that a fault shows on the parts that expose it before it reaches main, not only
in the branch that happened to look at them.

The list is [`tools/guard/list`](../tools/guard/list), one file for each part
and one line for each step, a blank line between, so that two branches that
change different answers merge by themselves. The job is
`parts` in `check.yml`, three machines side by side. The recorded answers are a
watch for lost ability, not a promise about old files.

## What is run

On each part: open the file, hole, cut with a block, round an edge, hollow,
move a face, mirror, and after each of these that builds, save as STEP, open
the file again and let OpenCASCADE read it. A few made parts carry their own
steps instead, such as ellipsoids used to cut, join and trim.

For each, the list records:

| Field | Meaning |
| --- | --- |
| `is` | `exact`, `approx` or `refused` (with its `code`) |
| `solids` | how many solids |
| `volume`, `within` | the volume and what the figure can be off by: the exact interval, or the weight over the solid's own faces with the error it states. None where the solid has no weight. It never comes from the drawing |
| `closed` | whether the drawing is a closed mesh: `closed`, `open` where a face is left out or a side has no twin, `refused`, or `another volume` where it is closed and does not hold what the solid weighs |
| `read` | on `open`: whether the opening left work to read the solid, in the one allowance a job on a file has |
| `request` | on `open`: `exact` where every solid is exact once the proofs that opening left are asked for |
| `reopen` | what saving and opening again gave: `exact`, `request` for exact on request, or `approx`. An exact solid may be fitted by 1 nm to the rounded numbers of its file, so a volume that differs by no more than that over its surface is the same |
| `file` | the volume OpenCASCADE reads in the saved file |
| `mesh` | the volume of OpenCASCADE's mesh of the saved file, only where it is more than 0.5 % off `file` |

Beside the answer, a line carries `truth`: the volume the step should give, from
outside the code. It is a formula for the ellipsoids (`"truth_by":"formula"`)
and otherwise OpenCASCADE doing the step itself (`"occt"`,
[`truth.py`](../tools/guard/truth.py)). Where OpenCASCADE cannot do the step,
there is none, and the answer is judged by the record and by the saved file.
Where it is shown to be wrong, or the two cannot be settled, the line says so
with `"truth_by":"none"` and a `"note"`.

## Census files

A dozen files of the public STEP census with many spline patches are listed with
their census id (`"census"`). Opening them is heavy, so a change that costs work
shows on them first: a solid turns into surfaces. They are fetched one by one,
checked against the census's pinned SHA-256 and never stored here (see the
[source and licence scope](archive/milestones/R8-public-step-census.md#source-and-licence-scope)).
The address is a
[public copy of the chunk's first 1,000 files](https://github.com/concept-collection/abc-step-1000):
the census archive itself is one 1.5 GB file on a server that is often down.
Each is only opened, and its one line records:

| Field | Meaning |
| --- | --- |
| `solids`, `surfaces` | the bodies that open as solids, and those left as surfaces |
| `read_work` | the work the approximate reading of the file took |

It fails on fewer solids, or on more than a third more work with no more solids.

## What fails a batch

- a volume that differs from `truth`, also on a step that was refused before
- a saved file OpenCASCADE reads with another volume
- a saved file OpenCASCADE reads right but meshes to another volume, which is
  its own fault: other programs would draw and weigh it wrong
- built to refused, or a crash where there was a refusal
- exact to exact on request, or either to approximate
- drawing closed to anything else
- an opening that no longer leaves work to read the solid
- another number of solids
- a volume outside what the recorded figure states
- the same for the saved and reopened part
- a part on which the kernel uses over three times the processor time recorded
  (`cpu`), measured against its neighbours on the same machine

A change toward `truth` is not worse, whatever was recorded. An answer that
gets better does not fail either. The job's summary names it, so that it can be
recorded; until it is, it is not protected.

## Changing a recorded answer

A branch that means to change an answer changes the line in the list in the same
branch and gives a new `"why"` on it. The job compares the list with the base's
and fails on a weakened line, a changed step or a new `"fault"` mark without a
new `"why"`. To get the new answers, take the job's `check-guard-answers-*`
files, or run:

    pip install cadquery-ocp==8.0.1.2.0
    cargo build --release -p catallax-features --example guard_probe
    python3 tools/guard/guard.py run --probe target/release/examples/guard_probe --parts NAME --out answers.jsonl

A line marked `"fault"` records what main does where that is known to be wrong.
It is not an answer to keep. The change that repairs it records the new answer
and drops the mark.

## How a part is chosen

A part earns its place by something no listed part covers, at a cost the job
can bear:

1. A kind of face or contact. `python3 tools/guard/kinds.py FILE...` names a
   file's kinds: pairs of surface types that meet at an edge, smoothly or at an
   angle, seams, poles, faces with holes, several solids, voids.
2. A behaviour: a step that builds, or refuses with a code, that no listed part
   shows.
3. A fault that reached main: add a part of its kind, not only the one part that
   showed it.

Each kind and behaviour is covered about eight times where parts exist, the
cheapest first. All parts together are kept to about nine minutes on each of the
three machines (`seconds` on a part's `"open"` line, as measured there, four
parts at a time), so that the job ends within half an hour on a slow one, its build included. No
part over about four minutes is listed: a slow runner would time it out.

The sources are public: the 422 files made with Claude 3D Builds in
[`public-parts.jsonl`](../tools/guard/public-parts.jsonl), fetched by address
and hash and never stored here, and made parts written by
[`make_parts.py`](../tools/guard/make_parts.py) (walls, cuts beside a pole,
Booleans with balls and dented spline plates, a bar with corners in its side)
and by the hollow reviews (turned parts). The made files that are listed are
stored in `tools/guard/parts`.

## Adding and cutting a part

To add, write one line for the part and let the runner propose its steps and
write its file in the list:

    echo '{"part":"name","file":"tools/guard/parts/name.step"}' > new.jsonl
    python3 tools/guard/guard.py record --probe target/release/examples/guard_probe --sources new.jsonl --out tools/guard/list
    python3 tools/guard/truth.py --parts name

`truth.py` prints every line that differs from its truth. Look at each before
committing it: either the answer is wrong and takes a `"fault"`, or OpenCASCADE
is and the line takes `"truth_by":"none"` with a `"note"`.

When the judge itself changes, `truth.py --again` computes the volumes it gave before
anew and names those that moved. Give each such line a new `"why"`.

Use `"url"` and `"sha256"` in place of `"file"` for a public file elsewhere. An
address that ends in `.gz` is unpacked, and the hash is that of the STEP file.
A step of your own goes in `"steps"`, a recipe step on the import `part`.

To cut a part, delete the lines of its file but the `"open"` one and put
`"retired":"reason"` on that one. A later change may delete the file.

## A branch that edited the old list.jsonl

The list was one file, `tools/guard/list.jsonl`, before it was a folder. A
branch that changed it merges main, where git reports the file as changed on one
side and removed on the other, then turns its changes into the part files:

    git merge origin/main
    python3 tools/guard/guard.py convert
    git add -A tools/guard && git commit

The command keeps both what the branch changed and what main has changed since,
line by line and figure by figure. Where both changed the same figure it keeps
the branch's, names the line and ends with status 1: run those parts to see
which is right.

## The full run

`guard full` (`.github/workflows/guard-full.yml`, each Sunday and by hand) runs every
public source, the turned parts and everything `make_parts.py` writes, on a
base and on the branch, judges both by OpenCASCADE and fails on each answer that
is worse on the branch. What both have wrong in the same way it names on a line of its own. It needs no recorded list. On a Sunday the base is main of a week before. Start it by hand before a
release and when a change is large.

## The speed

`guard speed` (each night, `full.yml`) times 16 parts on the last good night's engine and on today's. Each engine
is built with its own probe, so a probe may use what the older engine does not have. Only steps that both answer
alike are timed: a step that one refuses and the other carries out is more work, not slower work. The report names
the steps left out.
