# When a tolerant solid is valid

## What was read

Jianchang Qi and Vadim Shapiro, "Topological Formulation of Tolerant Solid Modeling". Read in full from the Wisconsin preprint. Its header says it is to appear in Computer-Aided Design 38(4):367-377, 2006. The journal typesetting was not obtained.

David J. Jackson, "Boundary representation modelling with local tolerances", 1995. Read in full. Used here for the representation only. The Boolean steps are in [the contact note](01-boolean-contact.md).

Segal, M., "Using tolerances to guarantee valid polyhedral modeling results", Computer Graphics 24(4):105-114, 1990, as printed in Jackson's reference [7]. Abstract only. The paper is not open. No theorem is taken from it beyond the abstract and that citation: per-feature tolerances, so a consistent polyhedral input produces a consistent polyhedral output, with the tolerances carried along instead of one global epsilon.

Shiaofen Fang, Beat Bruderlin and Xiaohong Zhu, "Robustness in solid modeling: a tolerance-based intuitionistic approach", Computer-Aided Design 25(9):567-576, 1993, as printed in Qi and Shapiro's reference [11]. Abstract only. The paper is not open, and the 1992 dissertation was not obtained. The abstract says relations are computed from tolerances, the tolerances are updated to keep the relations, and Booleans on planes and natural quadrics are proved under that scheme. No step below is taken from it.

## The problem

A tolerant solid is one body. Each vertex, edge and face may carry a tolerance, and exact means the tolerance is zero. The question is not whether every edge meets its neighbour at a point. It is whether the points that are unambiguously inside, and the points that are unambiguously outside, still describe one bounded solid with a non-empty interior, at a resolution no finer than the data and the test support. A connectivity check does not answer that. A repair that moves geometry inside that resolution is not required for it.

## The method

Three sizes stay distinct. Lambda is the accuracy of the stored points, the radius of the uncertainty ball. Delta is the precision of point membership. Epsilon is the solidity tolerance. The preprint requires epsilon >= delta >= lambda.

Membership at precision delta returns IN in the delta-interior, OUT in the delta-exterior, and ON otherwise. ON is a band of width delta about the boundary. A point classified IN or OUT is more than delta from the boundary.

A set interval is an open inner bound contained in a closed outer bound. Every set between them is a candidate. The interval is epsilon-regular when shrinking the outer by epsilon lands inside the inner, and growing the inner by epsilon covers the outer. An epsilon-solid is an epsilon-regular interval whose inner is non-empty and whose outer is bounded (definition 2.12).

For a representation queried at precision delta, definition 2.12's conditions (8) are: the epsilon-interior of the delta-closure is contained in the delta-interior, and the delta-closure is contained in the epsilon-closure of the delta-interior, with epsilon >= delta. An empty delta-interior or an unbounded delta-closure is not an epsilon-solid at any epsilon.

Theorem 2.11: any subinterval of an epsilon-regular interval is epsilon-regular. Theorem 2.13: any subinterval of an epsilon-solid is an epsilon-solid. A computable outer interval that passes certifies every tighter interval inside it, including the unknown set. Store the smallest epsilon that passes. A larger one also passes.

Definition 3.1: a representation is valid when membership on that data induces an epsilon-solid, with epsilon >= delta >= lambda.

Jackson's spheres, tubes and slabs are one way to build the bounds. The outer is the set grown by the local tolerances. The inner is the set shrunk by them. Coincidence at the sum of two tolerances decides whether two regions meet. The monotone rule keeps the grown boundary at least as thick as the corners on it.

The check:

1. Read the body once. Exact entities have tolerance zero. The others keep the stored tolerance.
2. Build a conservative inner and outer at a delta no smaller than lambda. Conservative means the computed inner sits inside the true interior and the computed outer contains the true closure.
3. Test the two inclusions at an epsilon >= delta. If they fail, raise epsilon to the smallest value that passes, or refuse if that value is past the use.
4. Require the inner non-empty and the outer bounded.
5. Do not repair a gap, a crack or a dangling face that lies inside epsilon of the boundary. Section 3.2: merging vertices whose zones overlap can collapse a valid polygon to a point, and re-intersecting edges that miss by less than epsilon is not required for membership to induce an epsilon-solid.

## What it guarantees, and where it fails

If the inclusions hold, the interval is an epsilon-solid, and so is every subinterval. Classical regular solids are epsilon = 0. An epsilon-solid need not be a classical solid.

The test does not say the boundary is a manifold, and it does not say two edges meet. A connectivity check can reject an epsilon-solid (corners that miss) and accept a non-solid (vertices merged because their zones overlap). Both are in section 3.2.

The test does not produce the interval. The Hausdorff claim, that the inner and outer of an epsilon-regular interval, and their boundaries and complements, lie within epsilon, is proved in their earlier note [24], not in this paper. This note does not repeat it. Section 4.2 leaves epsilon-continuity, epsilon-homeomorphism and epsilon-regularised Booleans open. Those operations need not distribute, because an epsilon-solid is an interval. No Boolean is given. Jackson's algorithm is the construction. This test is the acceptance condition.

A membership neighbourhood smaller than delta mixes IN, ON and OUT (section 3.1). Healing that mixture moves geometry the test cannot tell apart.

## Cost

Two inclusions, plus non-empty and bounded. Building the bounds is one offset by the tolerance already stored on each entity. The preprint gives no operation count. Refusing to heal inside epsilon removes the usual repair.

## How OpenCASCADE does it

No 7.9.3 file read for this note implements this test. OpenCASCADE does the bookkeeping the test is about. `BOPDS_CommonBlock` groups pave blocks and faces that coincide within a tolerance. `UpdateVerticesOfCB` writes that tolerance onto the vertices. `IntTools_FaceFace` intersects at the sum of the face tolerances and sets the section tolerance from the deviation it measured. `BRepLib_ValidateEdge` then checks an edge against a tolerance by sampling or by a max-distance search. That check is the subject of [the edge-gap note](07-edge-gap.md). It is not this inclusion.

The pave-filler warnings (no valid range, edge too small to split, positioning that creates small edges) are where a tolerance has swallowed topology. The inclusion would accept that when the feature is inside epsilon, and reject it when the interior is gone. The warnings do not make that distinction.

## What it would replace

The split between an exact solid and a tolerant solid, as a difference of kind. Exact is the same solid with zero tolerances. Jackson's sphere, tube and slab is the representation. Definition 3.1 is the predicate.

A connectivity-only check, and a repair that re-intersects or merges inside epsilon, are the two procedures section 3.2 says are the wrong test. The archived note `docs/archive/research/cp2-grill/exact-tolerant-coexist.md` recommends one topology with a tolerance per entity, and treats the split as a migration path. Section 7 of `docs/archive/research/cp2-grill/t-smarter-research.md` marks Segal, Fang, and Qi and Shapiro unread. Segal and Fang remain abstracts.

## Sources

- Qi, J. and Shapiro, V. Topological Formulation of Tolerant Solid Modeling. Wisconsin preprint, header stating Computer-Aided Design 38(4):367-377, 2006. Read in full.
- Jackson, D. J. Solid Modeling 1995, pages 247-253. Read in full. Representation only.
- Segal, M. Computer Graphics 24(4):105-114, 1990. Abstract only.
- Fang, S., Bruderlin, B. and Zhu, X. Computer-Aided Design 25(9):567-576, 1993. Abstract only.
