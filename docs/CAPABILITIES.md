# Capabilities and limits

This page describes Catallax v0.7.0. The SolidDraft notes retain the v0.8.0 application evidence; SolidDraft was not rerun. Use the [roadmap](../ROADMAP.md) for planned work, the [recipe](RECIPE.md) for supported input domains and the [verification protocol](VERIFY-INTERFACE.md) for what an answer proves.

## What works today

- The B-rep builds stock solids, sketches, named parametric features and Booleans in supported configurations. It stores analytic and spline definitions and keeps operation-derived face and edge names through supported edits. Shell, draft, variable fillets, freeform sweeps and spline cuts still have gaps.
- STEP import distinguishes admitted solids, partial openings and retained surfaces. Unproved surface previews do not count as editable solids. Checked STEP export writes analytic geometry or labels a fitted result approximate. Assemblies can carry shared parts, placements, names, colours and supported semantic PMI. IGES, closed-mesh import and scan fitting cover limited domains.
- Geometry queries cover supported mass, distance, clash, clearance, section, silhouette and hidden-line cases. General cone and torus intersections and all three unchanged phase 2 chains still refuse in the release scoreboard.
- Both evaluators use the same recipe definitions. The field builds supported lattices and gyroids, with separate print and mass stand-in requests. [The comparison route](COMPARE.md) reports sampled agreement, disagreement or unresolved checks. It does not certify a whole body.
- SolidDraft uses Catallax for modelling, assemblies and drawings. A kernel library result does not by itself establish app acceptance. The [CLI](BUILDING.md) can replay requests and compare strict output bytes across worker counts.

## STEP exports

OpenCASCADE read both writers' exports at `e554b7f26c8a2c40a0b8715b423991195690c722`. The paired set contains the [P1](research/step-census-phase-6/README.md) reference positives for which both writers produced a document. The frozen set also counts missing exports against each writer.

| Check and input set | Catallax | OpenCASCADE self-export |
| --- | ---: | ---: |
| **Normal read**, paired | **2,655/2,656 (99.96%)** | **2,639/2,656 (99.36%)** |
| Normal read, frozen reference positives | 2,655/2,706 (98.12%) | 2,688/2,706 (99.33%) |
| Normal read, entire P1 selection | 2,663/3,000 | 2,694/3,000 |
| Strict raw stress, paired | 846/2,656 | 824/2,656 |
| Strict raw stress, frozen reference positives | 846/2,706 (31.26%) | 830/2,706 (30.67%) |

**Admission only:** Catallax admitted complete solids on 2,730/3,000 inputs. OpenCASCADE's 2,706/3,000 healed-valid inputs define the reference set. The [published per-file census](evidence/native-step-periodic-traces-p1.csv) at `c26b3f99a2e2967bdbf931243d2948b2ed42bd3b` supplies Catallax's admission count and 846 strict raw passes. The comparison reused those passes rather than rerunning the raw check on Catallax.

A normal read uses default transfer with no explicit fix. The whole shape must be valid, contain at least one solid and have no free shell, face, wire, edge or vertex. Every solid must be valid. Passing does not prove that every boundary survived.

Of Catallax's 51 misses on the frozen set, **one was a reader failure**. The other 50 produced no document: 28 open timeouts, 10 memory stops, 10 export refusals and two surface-only inputs. Three OpenCASCADE controls were unavailable on the full selection.

## Release evidence

| Edit chains | Catallax v0.5.0 | Catallax v0.7.0 | OpenCASCADE | SMLib |
| --- | ---: | ---: | ---: | ---: |
| P0–P5 | 11 of 13 | 11 of 13 | 11 of 13 | 7 of 13 |
| Phase 2 targets | 0 of 3 | 0 of 3 | 3 of 3 | 3 of 3 |
| Census parts | 9 of 10 | 9 of 10 | 10 of 10 | 8 of 10 |

The [comparison evidence](evidence/v0.7.0-comparison.md) records the same-input rerun and the separate result for the tagged P8 fixture: both shapes built, but the edit display timed out. Both releases scored [31 of 61 coverage points](COVERAGE.md#release-recounts), with one full line and 60 partial lines.

| Historical STEP census, 3,000 files | Catallax v0.5.0 | Catallax v0.7.0 | OpenCASCADE, v0.7.0 run |
| --- | ---: | ---: | ---: |
| Complete-source checked solid exports | 767 | 841 | — |
| Healed-valid solids | — | — | 2,706 |

The v0.7.0 census preserved all 822 checked exports from the [P1 baseline](research/step-census-phase-6/README.md) and gained 19. All 841 passes are in the fixed OpenCASCADE cohort, 1,189 short of the 2,030 D1 target. Full solid admission is a separate count of 2,730. The [per-file evidence](evidence/v0.7.0-comparison.md#step-census) records refusals and the two kernels' different pass criteria. The v0.5.0 census used an older protocol and recorded 889 full admissions and 2,701 healed-valid OpenCASCADE files. SMLib was not run in either STEP census.

## Imported-solid direct edits

`catallax_import::direct::DirectSolid` holds the admitted source body. `apply` builds a private candidate and publishes it only after sewing and numerical admission. A refusal leaves the source and edit history unchanged. Use `body()` for export, not `source_faces()`.

| Request | Supported construction |
| --- | --- |
| `DeleteFace` | Remove a four-sided face between planar side supports and parallel end planes, or extend planar neighbours to meet: three at one corner, or four along one new edge. |
| `DeleteFillet` | Remove a four-sided cylindrical blend between planar side supports and parallel end planes, or a chain of cylindrical blends that meet each other, such as mitred rounds, by extending their planar supports to meet. |
| `DeleteHole` | Remove connected inward coaxial cylindrical and conical walls, such as chamfers and countersinks, and blind or stepped caps, then remove complete mouth loops. |
| `MoveFace`, `OffsetFace`, `ReplaceFace` | Rebuild a planar or cylindrical support and its shared boundaries. Cylinder caps must be perpendicular to the axis, and a cap on a cone slides its rim along the cone. `MoveFace` can first turn a planar support about a line. Where the face alone refuses, tangent rounds along a planar face move with it when every face they touch contains the move, and the coaxial tori of a cylinder grow with its radius. |

Edits retain face correspondence and record sewing and endpoint corrections separately from the requested movement. A rational construction does not make a numerical imported body exact. General spline replacement and higher-valence corner reconstruction are outside these paths. These are library APIs, not SolidDraft commands.

## Display meshes

`catallax_mesh::mesh_body` builds a mesh tagged with input model face IDs. The default chord tolerance is 0.01 mm. Faces share one polyline per edge. The report records chord error and available angular, edge-length and aspect-ratio checks. A resource or precision limit refuses the mesh rather than returning an unchecked result at a looser tolerance. `mesh_body_reusing` can reuse a face when the supporting definition, trim, boundary samples and controls match. See the [recipe's application entry](RECIPE.md#63-application-entry) for picking and revision details.
