## 2027-01-01: A slot over a floor is blind

Pieces: judge interface, catallax-app

Change: `recognition::recognise` reads a slot as blind (`Slot::through = Some(false)`) when any face closes either end, including a floor split into several faces, a stepped or slanted floor, and a floor on a loose or spline face.

Why: The slot end test looked for one face whose every edge was a slot wall. A fused capsule tool leaves the floor in several faces, so each had an edge of its own and the slot was reported through while the material was there.

Migration: Callers that read `Slot::through` receive the true answer for existing blind slots. No signature or file format changes.
