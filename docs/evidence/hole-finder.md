# The hole finder

`catallax_app::recognition` finds round holes, bosses and slots on exact, numerical and tolerant bodies. The rules are in [piece 6](../pieces/06-measurement.md#feature-recognition).

## Root cause and class

- **Root cause.** A hole's end was judged from the corners of the next face's other edges. Having a corner is no property of a hole. A face bounded by whole circles has none, so nothing said whether the hole opened there, and the hole was dropped. The old finder also took only bodies in an exact model and only faces stored as cylinders.
- **Class.** Every hole whose end face has no corner beyond it: bolt circles in flanges, discs, caps and hubs, holes in the side of a rod, and holes in round bosses and round counterbore floors. Beyond that, every hole on a numerical or tolerant body, and every hole wall stored as a spline, as a cone or cut open along its length.
- **Method.** The border where the hole ends says it. The next face leads away from the axis there or towards it. This is the edge convexity of the attributed adjacency graph (Joshi and Chang, 1988), read at the hole's own rim. What counts as a hole wall follows from the pin that fits it: the wall holds the pin on more than half of a turn, there is a way in, and nothing stands inside.
- **What it replaces.** `reaches_beyond`, the ruling-edge rule for open walls and the exact comparisons between all pairs of faces are deleted. SolidDraft's own rule for the holes of round flanges can go with this version.

## Counts

[`judge.py`](../../tools/hole-finder/judge.py) decides what a hole is without the finder's rules: it takes each round face of an OpenCASCADE solid as a place to look and asks the solid at points just inside and outside the radius, across the middle, between two walls and past the ends. It pairs each hole with one report, so a hole reported twice shows, and compares through and depth. [`make_parts.py`](../../tools/hole-finder/make_parts.py) drills parts at random in known places: plates, discs, rods, cones, balls and balls pulled out of round, with holes up to 30 degrees off square, plain, blind, pointed, counterbored, countersunk, grooved and tapered. Half of the parts have every face and edge rewritten as splines.

"Before" is `695b9d9f0`, which had no entry for a numerical or tolerant body. Most opened files are one of those, and that is most of the difference.

| | Holes | Found before | Found now | Missed | Reported twice | Reported, none to the judge |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 390 made parts, holes known | 1,658 | 28 | 1,658 | 0 | 0 | 0 |
| 422 public files, of which 329 judged | 1,095 | 18 | 1,088 | 7 | 0 | 2 |
| FreeCAD library, 2,900 files of which 2,859 judged | 2,914 | 419 | 2,892 | 22 | 13 | 21 |

| Of the holes found now | Through or blind differs | Depth differs |
| --- | ---: | ---: |
| Made parts | 0 | 0 |
| Public files | 3 | 0 |
| Library | 49 | 1 |

The judge left out files it could not finish in 120 s. The library row was judged just before the last fix; after it, the same 4,654 holes are reported in all 2,900 files. The library is the [FreeCAD library](https://github.com/FreeCAD/FreeCAD-library). Its files were not used to write the first rules, but its runs led to several since, so its row is not blind. The last 114 made parts, with 454 holes, were made after the last change to the rules.

## The disagreements

- **Missed.** On the public files, two are half rings of holes drawn with their halves about 0.1 mm apart, of which the finder joins the parts and the judge does not. The other five are short cones, as chamfers and flares are. In the library, 18 are short cones or cross-head recesses. One wall has no height, one is a pair of notches no pin fits between, one is a fan's frame with the hub in it, and one is half of a ring in two parts.
- **Reported, or reported twice.** 22 of the 34 in the library are in one truck model. It lists 60 separate solids as cavities, with their shells written inside out and marked as reversed. Together that is right, and each shell encloses a positive volume here. OpenCASCADE gives those shells the wrong way out, so the judge takes real holes for pins. Four are holes at a rounded corner whose wall goes 195 to 210 degrees round, which the judge's coarser places count as slot ends. Four are bores with small clips standing in them. Four were not settled. On the public files, one is the crest of a modelled internal thread and one a round opening of 54.6 mm with a few clips in it.
- **Through or blind.** The five files looked at in section end in a rounded ledge or floor. A pin stops there, and the finder says blind. The judge looks 0.01 mm past the wall, where a rounding has hardly begun. They hold 39 of the 49. On the public files, two holes run half onto a floor and half past it, and one is a ring in two parts.

## Cost

An exact or numerical body charges a few units and stops at the deadline. On a shared machine, the middle one of three runs:

| Part | Holes | Time |
| --- | ---: | ---: |
| Round disc with a square grid of holes | 1,600 | 0.07 s |
| The same | 6,400 | 0.53 s |
| Disc with 400 ring grooves, one in another | 1 | 0.05 s |
| Bore with 400 steps | 401 | 0.07 s |

A tolerant body is read from what the file says of its lines, conics, splines and plain surfaces. One with several shells is drawn coarsely to place them. The most any body of the 422 files took was 14.6 million units, a valve with a hollow. A body too dear to draw keeps its shells as the file has them. Four library files (two bottles, a cup and a duct) have swept faces only the native carriers can read, and run out at 20 million.

## Known limits

- An opening that is not round is none, and neither is a modelled thread with no round wall left.
- An opening with a hub standing in it for half of its length, such as a fan's frame, is none.
- Where a tolerant body is too dear to draw, a passage between two sealed hollows can read as a hole.
