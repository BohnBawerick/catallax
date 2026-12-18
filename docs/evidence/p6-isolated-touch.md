# Isolated touch points in the spline pair search

This is evidence for the 6.2 item "Exact contact proof in the section and
pair searches". The pair search of two rational patches refused every exact
tangent contact with `intersect.spline-pair-tangent`: where both patches
meet with parallel normals, no cell certificate can accept the pair. Some
of these contacts are touches: the closed patches meet nowhere else.
The SSI corpus pair `c3n_parab_parab_apex` is one: `z = x^2 + y^2` against
`z = -(x^2 + y^2)`, both biquadratic graphs over the same square.

## The proof

When the cell search stops at an exact contact, it now tries one more proof
before it refuses. The proof needs what the graph gap proof already needs:
each cover is one polynomial map, the coordinate difference keeps one
direction, and the two other coordinates are a common invertible affine
projection. Every meeting then has equal parameters on both patches, and the
pair meets exactly where the height difference `h(u, v)` is zero. The contact
must also have equal parameters on both sides.

At the contact `p` the proof expands `h(p + q)` exactly. Its constant and
linear terms must be zero. Its quadratic part `Q` must be definite:
`A s^2 + B s t + C t^2` with `A > 0` and `4 A C - B^2 > 0`, after taking out
the sign of `A`. Then `Q(q) >= m |q|^2` with `m = det Q / trace Q`, the
smaller eigenvalue bound. A term `c s^i t^j` of total degree `d >= 3` is at
most `|c| r^(d - 2) |q|^2` on the box of half-width `r` round `p`. The proof
halves `r` until those terms sum to at most `m / 2`, so `h` has no other
zero in that box. The rest of the closed rectangle, in at most four pieces,
must keep the same strict sign by Bernstein coefficients, with the gap
proof's twelve splits.

The proof runs only where the search would refuse, under the request's
operation allowance, with a cap of 2,000,000 units. An unproved attempt
returns its charges, and the search refuses as before.

## Where the touch goes

`RationalAtlas::patch_meeting_with_border` returns the new
`AtlasPairMeeting::Touch`, with the exact point and the refusal it replaces.
The surface pair answer then has one point component and no curve. Every
other entry point of the pair search keeps the refusal, and so does the
tolerant Boolean, which has no reading of a touching tool. A touch does not
enter `PatchPairIntersection`, so no stored record changes.

## Results

The regression `opposed_paraboloids_touch_at_their_apex_only` in
`crates/catallax-intersect/tests/patch_atlas.rs` builds the corpus pair and
expects the touch at the origin from `patch_meeting_with_border`, the old
refusal without an operation allowance, and one point component and no curve
from `intersect_surfaces`. `crossing_saddles_keep_the_tangent_contact_refusal`
crosses `z = x^2 - y^2` with its mirror: the quadratic part is indefinite,
and the refusal stays.

The SSI corpus ran all 119 pairs in all four poses at main `20084a004` and
on this branch, on corpus revision `b04c8a6093a8b3505d865d1dd874ec3879ccb1f9`
with scorer mode `gsi`, tolerance `1e-6` and 100,000,000 units per pair and
pose. `c3n_parab_parab_apex` goes from `intersect.spline-pair-tangent` to an
exact answer in every pose, and the corpus's own scorer, which compares it
with the pair's exact truth, the isolated point `(0, 0, 0)`, marks all four
`PASS` where main had `ERROR`. Exact answers go from 277 to 281. No other run
changed its answer or refusal, and none rose in work.

The 477 frozen replay requests match every accepted answer digest. The
shapes, intersect, boolean and features suites pass.

## Limits

- Only pairs that are polynomial graphs over one common affine projection
  qualify. A touch between surfaces in general position still refuses.
- A degenerate contact, where the quadratic part is not definite, still
  refuses. The crossing saddles in the tests are such a case: they meet
  along two lines through the contact.
