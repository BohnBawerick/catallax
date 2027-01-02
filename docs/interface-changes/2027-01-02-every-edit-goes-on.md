## 2027-01-02: every edit goes on within a tolerance on any body

Pieces: catallax-features (steps), every caller that builds a recipe

Change: a step that edits a body and that the exact construction refuses is built within a tolerance on any body, not only on one that came from an opened file. It answers with a body within a tolerance, so a step after it edits that body. Where both constructions refuse, a caller gets the refusal as before: the exact code, or the code within a tolerance for a radius or a wall too large. Where the exact refusal names the face a round reaches or the largest radius, it is the refusal as it stands, and the other reason is kept as its cause. Faults of the request itself are not tried again, and `fillet.setback-too-long` is now one of them. A recipe that reads a field's stand-in is not tried.

Why: the same shape was refused when it was made in the program and built when it was opened from a file: a draft after a round, a round beside a drilled hole, a curvature round that runs on round a tangent rim.

Migration: code that expects a refusal from a part made in the program for one of these now gets a body. A round exactly at a proven limit may now build within a tolerance. A radius wider than a face stays `fillet.unsupported-overflow`, with what the construction within a tolerance found as its cause.
