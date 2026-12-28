# One weight for every closed solid

Measured on 28 December 2026: the recipes of this repository on GitHub's Linux runners, the 422 public files on a shared work machine. Release builds, one thread.

## Causes

- **A weight needed an exact solid.** Fitted, opened, edited and freeform solids had none in the kernel, so SolidDraft weighed them from the triangles of a drawing.
- **A number near zero was asked for against itself.** The default accuracy is relative, with a floor of 1e-30. A coordinate of the centre or a product of inertia that is exactly zero had to be enclosed to 1e-30 whatever the size of the part.
- **Second moments of a cut spline wall took the slow way.** Where the weight of a patch is a product, its volume and centre are integrals along the edges alone. Its second moments have the same form with a higher power of the weight, but were summed over the whole face.

The last two together are why the properties of a small part with a round on a spline wall took 100 million units and more than a minute. Its volume alone took 1.2 million.

## Class

Every closed solid, whatever made it: exact, fitted, freeform, opened or edited, with hollows and several lumps. For the proofs: every centre and tensor, and every trimmed patch whose weight is a product.

## Method

- **Faces to edges.** By the divergence theorem every property is a sum over the faces. By Green's theorem the share of a face is an integral along its edges, in the parameters of its surface (Gonzalez-Ochoa, McCammon and Peters 1998; Gunderman, Weiss and Evans 2021). Whole stretches between knots are summed once and read by interpolation in Chebyshev points.
- **Edges by their nearest points.** The place of an edge on a face, and how fast it moves, come from the shared evaluator. A boundary that goes round a pole, a tip or a ring is put together from its turns.
- **Adaptive quadrature.** Gauss and Kronrod with 7 and 15 points, with QUADPACK's estimate. A stretch ends where an edge crosses a knot.
- **Loose edges.** Where an edge is off its faces, the strip from each face to the edge is summed too. The boundary then closes, and the result does not depend on where the part stands.
- **The stated error** is what two rules of different order differ by, plus the area of each face times the tolerance of the face or its edges.
- **Against the whole.** A centre is one vector and an inertia one tensor. Each number is asked for against the size of the whole, which a turn keeps.

The papers are cited from knowledge and were not reread. [`weigh`](../../crates/catallax-measure/src/weigh.rs) takes faces and edges through two small traits, so the one solid needs an adapter and no new method.

## What it replaces

The second, sharper measurement of a turned copy whose numbers came out near zero. The test's own weight of freeform parts from their triangles. In SolidDraft: the weight from the drawing and from samples of it.

## Proof

### Recipes with a proof

RECIPES

### 422 public files against OpenCASCADE

PUBLIC

### The FreeCAD library

LIBRARY

### Proofs

PROOFS

## Limits

LIMITS
