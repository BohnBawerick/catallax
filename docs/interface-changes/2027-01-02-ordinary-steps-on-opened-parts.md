## 2027-01-02: imprint, changing rounds, draft and two exports take ordinary requests

Pieces: catallax-import (edits within a tolerance), catallax-step (writer), every caller of either

Change:
- An imprint path may lie up to 0.01 mm off the face it marks, the gap that opening a file joins. It was 0.000001 mm. An open path that stops within that of the border of its face crosses it.
- A union or subtract whose shared line runs into a corner where two boundaries of a face touch is built. It refused with `tolerant.gate`.
- A changing round takes the edges that its edge runs into tangentially, each with the radius it comes to them with, and one whose radius does not change is an ordinary round.
- A changing round can end on a wall of two faces, and meet two others at a corner.
- A draft whose tilted face comes off a round rim on one side refuses with "the tilted wall leaves the face that it goes on into". It said that nothing tells whether a part of the body stays.
- The STEP writer writes a spline face whose trims are not rows of its spline on that surface, unless `Seams::Required`. A loft joined to a body refused with `step.unsupported-geometry`.

Why: each was an ordinary request that the application's check found refused.

Migration: none. Code that expected one of these refusals now gets a body or a file.
