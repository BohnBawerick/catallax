## 2026-12-18: reduced moments for exact rational patch faces

Pieces: 6 (measurement)

Change: An exact rational patch face whose rational weight does not vary along the travel, or is a product of a profile and a travel factor, now takes the marginal programs that fitted sweeps used: volume, centroid and the new second-moment moments are integrated exactly along the travel, and its area is read from binary64 interval panels. A span whose weights become rational under a Möbius rescaling, such as a conic arc with middle weight `sqrt(1/2)`, is rescaled first. Inertia is taken about the point of the centroid's enclosure with the fewest binary fraction digits instead of its midpoint. Fitted bands keep their programs.

Why: SolidDraft's mass properties of ruled and smooth elliptic lofts ran past the 100M allowance at the default accuracy. See [the loft mass evidence](../evidence/p6-loft-mass-properties.md).

Migration: None for callers. The enclosures of these bodies' properties, and of every body's inertia, can differ from the earlier ones while still holding the exact values; a recorded enclosure comparison must compare containment, not bytes.
