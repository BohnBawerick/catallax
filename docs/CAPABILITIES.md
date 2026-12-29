# Capabilities and limits

This page describes Catallax v0.8.0. The SolidDraft notes keep the SolidDraft v0.8.0 application evidence; SolidDraft was not rerun. Use the [roadmap](../ROADMAP.md) for planned work, the [recipe](RECIPE.md) for supported input domains and the [verification protocol](VERIFY-INTERFACE.md) for what an answer proves.

## What works today

- The B-rep builds stock solids, sketches, named parametric features and Booleans in supported configurations. It stores analytic and spline definitions and keeps operation-derived face and edge names through supported edits. Shell, draft, variable fillets, freeform sweeps and spline cuts still have gaps.
- STEP import distinguishes admitted solids, partial openings and retained surfaces. Unproved surface previews do not count as editable solids. Checked STEP export writes analytic geometry or labels a fitted result approximate. Assemblies can carry shared parts, placements, names, colours and supported semantic PMI. IGES, closed-mesh import and scan fitting cover limited domains. A closed mesh can get [fitted planes, cylinders, cones, spheres and tori](evidence/p7-scene-solids.md) within a stated tolerance, and USD `BrepArray` data becomes checked solids.
- Geometry queries cover supported mass, distance, clash, contact, clearance, section, silhouette and hidden-line cases. General cone and torus intersections and the unchanged P8 chain still refuse in the release scoreboard.
- Both evaluators use the same recipe definitions. The field builds supported lattices and gyroids, with separate print and mass stand-in requests. [The comparison route](COMPARE.md) reports sampled agreement, disagreement or unresolved checks. It does not certify a whole body.
- SolidDraft uses Catallax for modelling, assemblies and drawings. A kernel library result does not by itself establish app acceptance. The [CLI](BUILDING.md) can replay requests and compare strict output bytes across worker counts.

## STEP exports

The [v0.8.0 census](evidence/v0.8.0-comparison.md#step-census) ran Catallax and OpenCASCADE on the 3,000 [P1](research/step-census-phase-6/README.md) files at the release commit. OpenCASCADE read both writers' exports. The paired set contains the reference positives for which both writers produced a document. The frozen set also counts missing exports against each writer.

| Check and input set | Catallax 0.8.0 | OpenCASCADE self-export |
| --- | ---: | ---: |
| **Normal read**, paired | **2,687/2,688 (99.96%)** | **2,671/2,688 (99.37%)** |
| Normal read, frozen reference positives | 2,687/2,706 (99.30%) | 2,687/2,706 (99.30%) |
| Normal read, entire P1 selection | 2,696/3,000 | 2,693/3,000 |
| Strict raw stress, frozen reference positives | 1,128/2,706 (41.69%) | 830/2,706 (30.67%) |

**Admission only:** Catallax admitted complete solids on 2,760/3,000 inputs. OpenCASCADE's 2,706/3,000 healed-valid inputs define the reference set. The OpenCASCADE strict raw figure is from the [published comparison](evidence/p6-normal-read-parity.md#results); this census did not rerun the raw check on OpenCASCADE's exports.

A normal read uses default transfer with no explicit fix. The whole shape must be valid, contain at least one solid and have no free shell, face, wire, edge or vertex. Every solid must be valid. Passing does not prove that every boundary survived.

Catallax misses 19 reference files. 18 produced no export in time: 11 openings ran past the 600-second deadline, 4 exports were written but their raw check ran past it, 2 openings hit the memory guard and one file opened as a surface model. One export, `00009392`, fails the read. Where the census's exchange check ran out of time, the reads were measured again on their own; that supplies four Catallax and eight OpenCASCADE reads. Two OpenCASCADE self-exports did not finish even in 1,800 seconds and count as misses. The [census](evidence/v0.8.0-comparison.md#normal-read-against-opencascade) lists each file.

The census also applied the suite's [file-exchange rule](CAPABILITY-SCORECARD.md#file-exchange-rule) for the first time on all 3,000 files. It passes 2,569 files and fails 112. Of the failures, 98 are fidelity checks; a diagnostic traces 96 of those to OpenCASCADE's own measures disagreeing with each other, and the other two may be wrong answers ([details](evidence/v0.8.0-comparison.md#file-exchange-rule)).

## Release evidence

| Edit chains | Catallax v0.5.0 | Catallax v0.7.0 | Catallax v0.8.0 | OpenCASCADE | SMLib |
| --- | ---: | ---: | ---: | ---: | ---: |
| P0–P5 | 11 of 13 | 11 of 13 | 11 of 13 | 11 of 13 | 7 of 13 |
| Phase 2 targets | 0 of 3 | 0 of 3 | 2 of 3 | 3 of 3 | 3 of 3 |
| Census parts | 9 of 10 | 9 of 10 | 9 of 10 | 10 of 10 | 8 of 10 |

The [comparison evidence](evidence/v0.8.0-comparison.md#edit-chains) records the same-input rerun of all three kernels. The lofted duct and the curved housing now build, export and take their edits. The v0.5.0 P8 fixture, the general cone and torus, and census part `00000173` still refuse. On the [tagged P8 fixture](evidence/v0.8.0-native-p8.json), Catallax built the part but its display passed the 120-second deadline. The [v0.8.0 coverage recount](evidence/v0.8.0-coverage.md) scores 31.5 of 61 points, with two full lines and 59 partial lines, against [31 of 61](COVERAGE.md#release-recounts) for v0.5.0 and v0.7.0. The [v0.7.0 comparison](evidence/v0.7.0-comparison.md) keeps the previous release's runs.

| STEP census, 3,000 files | Catallax v0.5.0 | Catallax v0.7.0 | Catallax v0.8.0 | OpenCASCADE, v0.8.0 run |
| --- | ---: | ---: | ---: | ---: |
| Complete-source checked solid exports | 767 | 841 | 1,128 | — |
| Complete-source solid admissions | 889 | 2,730 | 2,760 | — |
| Healed-valid solids | — | — | — | 2,706 |

The v0.8.0 census kept all 822 checked exports of the [P1 baseline](research/step-census-phase-6/README.md) and all 841 of v0.7.0, and gained 287. All 1,128 passes are in the fixed OpenCASCADE cohort, 902 short of the 2,030 D1 target. The raw check is version 2 at this release; v0.7.0 rescored under version 2 gives 844. The v0.5.0 census used an older protocol and recorded 2,701 healed-valid OpenCASCADE files. SMLib was not run in any STEP census.

| Capability scorecard, v0.8.0 | Jobs | Pass | Wrong | Crash | Timeout | Limit | Refusal | Unjudged |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Fast tier | 64 | 59 | 0 | 0 | 0 | 0 | 5 | 0 |
| Nightly deep tier | 176 | 116 | 0 | 0 | 0 | 18 | 18 | 24 |

The [capability scorecard](CAPABILITY-SCORECARD.md) counts jobs that pass every declared check. In the deep tier, kernel operations pass 103 of 156 jobs, complete edit workflows 4 of 4 and file exchange 9 of 16. 48 of the 61 coverage lines have no jobs yet. Catallax 0.7.0 predates the suite. [Every line and cell](evidence/v0.8.0-comparison.md#capability-scorecard) is on the comparison page.

## Imported-solid direct edits

`catallax_import::direct::DirectSolid` holds the admitted source body. `apply` builds a private candidate and publishes it only after sewing and numerical admission. A refusal leaves the source and edit history unchanged. Use `body()` for export, not `source_faces()`.

| Request | Supported construction |
| --- | --- |
| `DeleteFace` | Remove a four-sided face between planar side supports and parallel end planes, or extend planar neighbours to meet: three at one corner, or four along one new edge. |
| `DeleteFillet` | Remove a four-sided cylindrical blend between planar side supports and parallel end planes, or a chain of cylindrical blends that meet each other, such as mitred rounds, by extending their planar supports to meet. |
| `DeleteHole` | Remove connected inward coaxial cylindrical and conical walls, such as chamfers and countersinks, and blind or stepped caps, then remove complete mouth loops. |
| `MoveFace`, `OffsetFace`, `ReplaceFace` | Rebuild a planar or cylindrical support and its shared boundaries. Cylinder caps must be perpendicular to the axis, and a cap on a cone slides its rim along the cone. `MoveFace` can first turn a planar support about a line. Where the face alone refuses, tangent rounds along a planar face move with it when every face they touch contains the move, and the coaxial tori of a cylinder grow with its radius. A flat face that is moved without a turn has [no such limits on its corners and neighbours](evidence/move-flat-face.md): they go on along their own surfaces, roundings and bevels beside it go along, and what ends on the way goes whole. |

Edits retain face correspondence and record sewing and endpoint corrections separately from the requested movement. A rational construction does not make a numerical imported body exact. General spline replacement and higher-valence corner reconstruction are outside these paths. These are library APIs, not SolidDraft commands.

## Display meshes

`catallax_mesh::mesh_body` builds a mesh tagged with input model face IDs. The default chord tolerance is 0.01 mm. Faces share one polyline per edge. The report records chord error and available angular, edge-length and aspect-ratio checks. A resource or precision limit refuses the mesh rather than returning an unchecked result at a looser tolerance. `mesh_body_reusing` can reuse a face when the supporting definition, trim, boundary samples and controls match. See the [recipe's application entry](RECIPE.md#63-application-entry) for picking and revision details.
