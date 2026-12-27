# The hole finder

`catallax_app::recognition` finds round holes, bosses and slots on exact, numerical and tolerant bodies. The rules are in [piece 6](../pieces/06-measurement.md#feature-recognition).

## Root cause and class

- **Root cause.** A hole's end was judged from the corners of the next face's other edges. Having a corner is no property of a hole. A face bounded by whole circles has none, so nothing said whether the hole opened there, and the hole was dropped. The old finder also took only bodies in an exact model and only faces stored as cylinders.
- **Class.** Every hole whose end face has no corner beyond it: bolt circles in flanges, discs, caps and hubs, holes in the side of a rod, and holes in round bosses and round counterbore floors. Beyond that, every hole on a numerical or tolerant body, and every hole wall stored as a spline, as a cone or cut open along its length.
- **Method.** The border where the hole ends says it. The next face leads away from the axis there or towards it. This is the edge convexity of the attributed adjacency graph (Joshi and Chang, 1988), read at the hole's own rim. What counts as a hole wall follows from the pin that fits it: the wall holds the pin on more than half of a turn, there is a way in, and nothing stands inside.
- **What it replaces.** `reaches_beyond`, the ruling-edge rule for open walls and the exact comparisons between all pairs of faces are deleted. SolidDraft's own rule for the holes of round flanges can go with this version.

## Counts

[`judge.py`](../../tools/hole-finder/judge.py) decides what a hole is without the finder's rules: it takes each round face of an OpenCASCADE solid as a place to look and asks the solid at points just inside and outside the radius, across the middle and past the ends. [`make_parts.py`](../../tools/hole-finder/make_parts.py) drills parts at random in known places: plates, discs, rods, cones, balls and balls pulled out of round, with holes up to 30 degrees off square, plain, blind, pointed, counterbored and countersunk. Half of the parts have every face and edge rewritten as splines. "Before" is `695b9d9f0`.

| | Holes | Found before | Found now | Missed now | Reported, not a hole to the judge |
| --- | ---: | ---: | ---: | ---: | ---: |
| 120 made parts, 490 known holes | 490 | 11 | 490 | 0 | 0 |
| 422 public files, of which 332 judged | 1,531 | 18 | 1,524 | 7 | 2 |
| FreeCAD library, 2,900 files of which 2,847 judged | 2,888 | 455 | 2,870 | 18 | 32 |

Before, the finder had no entry for a numerical or tolerant body, and most opened files are one of those. That is most of the difference. False holes before were 0 in every set.

The judge left out files it could not finish in 120 s. The library is the [FreeCAD library](https://github.com/FreeCAD/FreeCAD-library), whose files were not used to write the rules. Its first run did lead to four of them: a pin has to fit between the parts of a cut wall, the way out has to be narrower than the pin by a thousandth, a wall needs a length, and a rim may start part-way round its curve. So the last row is not blind.

## The disagreements

The cylinders were looked at with sections through the material. The cones were judged by their size and place only.

- **Missed, 7 on the public files.** All are short cones, 0.07 to 1.3 mm long, as chamfers and flares are. The judge counts each as a tapered hole of its own.
- **Reported, 2 on the public files.** One is the crest of a modelled internal thread. The other is a round opening of 54.6 mm with a few clips in it.
- **Missed, 18 in the library.** Fifteen are cones, most of them in hexagon socket screws and four in cross-head recesses. Of the other three, one is a pair of small notches no pin of their size fits between and one has no height. The third, in a truck model, was not settled.
- **Reported, 32 in the library.** Twenty-three are in three files that list separate solids as cavities of one body. That says their faces look inwards, so a pin reads as a hole. Four are holes at a rounded corner whose wall goes 195 to 210 degrees round, which the judge's coarser places count as slot ends. Four are bores with small clips standing in them. One was not settled.

## Cost

Reading an exact or numerical body charges no work. Round discs with a square grid of holes, on a shared machine, the middle one of three runs:

| Holes | Faces | Time | Patterns found |
| ---: | ---: | ---: | ---: |
| 400 | 403 | 0.021 s | 1 |
| 1,600 | 1,603 | 0.117 s | 1 |
| 6,400 | 6,403 | 0.61 s | 1 |

A tolerant body is read from what the file says of its lines, conics, splines and plain surfaces. The most any body of the 422 files took was 1.4 million units. Four library files (two bottles, a cup and a duct) have swept faces only the native carriers can read, and run out at 20 million.

## Known limits

- A hole that a wider hole or a groove cuts in two is two holes.
- An opening that is not round is none, and neither is a modelled thread with no round wall left.
- A file that lists separate solids as cavities of one body is taken at its word, and their pins read as holes.
- An opening with a hub standing in it for half of its length, such as a fan's frame, is none.
