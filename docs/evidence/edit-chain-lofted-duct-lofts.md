# Lofted duct: lofts with algebraic chart coefficients

ROADMAP 6.2 counts the phase-2 [lofted duct](../../tools/checkpoint/phase2/P9-lofted-duct.json) among its three target edit chains. Its outer loft runs from a 40 by 20 rounded rectangle at z = 0 to a radius-12 circle at z = 40; the inner loft from a 36 by 16 rounded rectangle at z = -1 to a radius-10 circle at z = 41. At the edit-chain recount on main a82cb6f23 the outer loft refuses, and the inner loft refuses the same way when built alone. This page records why, what changed and how the bodies now built were checked. The subtract that makes the duct is a separate change.

## Why the carriers are algebraic

[RECIPE 4.12](../RECIPE.md#412-loft) gives each of the inlet's eight segments an eighth of the loop parameter and the outlet circle four quarter charts. Refining every chart at every breakpoint cuts each quarter at its middle, the 45-degree points (±r/√2, ±r/√2). The side carriers therefore have coefficients in √2, and the exact Möbius reduction in [LOFT-CASES](../LOFT-CASES.md) leaves them algebraic. The common-denominator carrier is degree 5 in u and linear in v.

## What main does with them

Measured on a shared build station in release builds, by probes inside the loft operation:

1. The whole-domain polar Jacobian proof refuses `loft.admissibility-unproven: whole-domain admissibility exceeded its finite proof cover` after 4,793,088 work. A ball evaluation of the power form narrows only linearly with the cell, and every enclosure walks the √2 definitions of the coefficients.
2. With that proof made, the chart cover needs 838 cell proofs on a 71 by 18 grid and 306M work. Each cell encloses its derivatives with interval jets, which bound `W X_u` and `X W_u` separately. Between horizontal sections the height's u derivative is exactly zero, yet its jet enclosure on one cell was [-657, 660], so cells had to be tiny before their projected margins turned positive.
3. With that cover, deciding which cells join G1 spent about 2.7G in exact zero proofs of seam coefficients.

## Change

- **Loft positivity** (`loft/proof.rs`, `loft/proof/bernstein.rs`). Where one ball evaluation does not prove a polynomial with algebraic coefficients positive on its box, the polynomial's tensor Bernstein form on the box is split by de Casteljau until every coefficient is positive or 16,384 cells are spent. Then the previous ball cover runs as before. Polynomials with rational coefficients keep the ball cover alone. For the duct the Bernstein form proves every polar span without splitting; the proof costs 2.2M work.
- **Chart cover** (`rational_patch/ball_bounds.rs`, `RationalAtlas::partition_with_ball_bounds`). Each knot span's homogeneous Bernstein controls are enclosed once at 128 bits, and the tangent numerators `W X' - X W'` are formed from them as Bernstein nets of balls. A coefficient that cancels exactly becomes a ball of the working width about zero. Each cell restricts the nets by de Casteljau and bounds its derivatives by the coefficient hulls over `W^2`. A cell's projection comes from rounded centre tangents of the same nets; only that projection's margin is proved, so it need not be exact.
- **Joins** (`loft::proof::smooth_joins`, `RationalAtlas::joined`). Where every section's incoming and outgoing tangents at an interval boundary are parallel with a positive dot product, the ruled or two-station surface has one tangent plane along that whole boundary. The atlas takes those joins without proving them again. It decides every other knot line once, from the two source spans, instead of once per cell pair. A crease shows as a cross-product coefficient of the two normal rows whose enclosure excludes zero, and needs no exact zero proof. Remaining seam identities screen their coefficients with 64-bit enclosures before any exact zero proof.

All of this runs only for lofts whose sections have algebraic coordinates. Every other loft and surface keeps the previous proofs, chart grids and charged work.

## Results

Release builds on the same station, with this change and the default 100M allowance per phase. The scoreboard runs used the loft steps of the duct recipe alone, through the same head-to-head driver and OCCT 8.0.1.1 check as the edit-chain scoreboard.

| Loft | Build work | Build time | Chart grid | Model faces | STEP faces | STEP work | OCCT check |
|---|---|---|---|---|---|---|---|
| outer | 23,351,981 | 0.81 s | 12 by 5 | 6 | 62 | 45,965,584 | valid closed solid, face count matches |
| inner | 28,077,245 | 1.00 s | 12 by 6 | 6 | 74 | 58,015,160 | valid closed solid, face count matches |

The edited forms, outlet radius 12.5 and 10.5, build in the same work to within 0.1% and pass the same check. STEP writes one face per chart cell.

Display and measurement do not fit the allowance yet. Display exhausts 100M at face 60 of the outer loft. The outer loft's volume enclosure to 1e-2 costs 763,861,091 work and 32 s; at width 1 it costs 672,941,079 work and 7 s.

## Volume witness

[`tools/checks/loft_volume.py`](../../tools/checks/loft_volume.py) integrates the RECIPE 4.12 definition of a two-section loft in floating point, without Catallax. By the divergence theorem the caps contribute nothing to `(x, y, 0) / 2`, so the volume is `(h1 - h0) / 2` times the integral of `x y_u - y x_u` over the side. The script prints the result at Gauss-Legendre orders 20, 40 and 80; for these lofts the three agree to 1e-10.

| Loft | Witness | Catallax measured volume | OCCT volume of the Catallax STEP export |
|---|---|---|---|
| outer | 24448.303020513 | [24448.30302051249, 24448.303020512692] at 1e-2 | 24448.303020512594 |
| inner | 18597.812119658 | encloses the witness at width 1 | 18597.812119657858 |
| outer, radius 12.5 | 25296.259580644 | not measured | 25296.259580644364 |
| inner, radius 10.5 | 19360.817751962 | not measured | 19360.817751961982 |

OCCT's volumes are `BRepGProp::VolumeProperties` with an adaptive tolerance of 1e-10; their reported errors are below 1e-15. The test `each_loft_builds_from_algebraic_charts` in `crates/catallax-app/tests/p9_lofted_duct.rs` builds both lofts inside 60M work each, checks two caps and four sides, and checks that a unit-wide volume enclosure holds the witness.
