## 2026-12-28: one way for an imported solid to become exact

Pieces: 8, SolidDraft

Change: every entry that opens a file builds a solid the same way: as written, then on its own surfaces with edges and corners placed where they meet, then with all its surfaces [fitted to each other](../pieces/08-step-import-repair.md#how-a-solid-becomes-exact). Nothing moves more than 1 nm, and the exact build proves the result from nothing. The planar repair, the binary-noise cleanup, the refit through written vertices, the cylinder radius repair and the rebuilt retry of the opener are gone. `open_step` tries each body on its own before any admission of the whole file.

Removed from the public interface: `PlanarIncidence`, `PlanarRepairMethod`, `PlanarRepairDiagnostic`, `SourceIncidence`, `CylinderRadiusRepair`, the refusal `planar_repair_not_verified`, the proposal kind `planar_incidence`, the fields `source_incidence` and `cylinder_radius` of a repair record, the record formats `catallax-import-repair/3` and `/4`, and the proposal format `/2`. `OLDER_REPAIR_FORMATS` names the two record formats.

Why: each of these repairs mended one kind of rounding on one surface at a time, and opening a file ran through them in turn. A solid whose rounding was of two kinds, or whose walls touch each other in a ring, passed none of them. On 1,279 public files 942 now open exact where 676 did, and none that was exact is lost. See [the evidence](../evidence/one-way-to-exact.md).

Migration:

- **Saved parts.** Faces keep their names, since those are the file's own entity numbers. A record of an earlier repair, in format `/2`, `/3` or `/4`, still reads. `rebuild` and `rebuild_source` refuse it with `validation_failed` and a message that asks for the file to be imported again. They say the same of any record that its own source file no longer gives, where a changed derivative used to be `hash_mismatch`. That code now means other source bytes and nothing else. `GapKind::Retired` is what a kind of change reads as that no version makes now. A caller that keeps the source bytes and reads them again, as SolidDraft does, needs no step from its user.
- **SolidDraft.** Drop the arm for `PlanarRepairNotVerified`, the copies of `SourceIncidence` and `PlanarRepairMethod`, and the wording for `planar_incidence` proposals. Parts saved with those fields can still be read by ignoring them.
- **A gap above 1 nm.** A flat up to 0.01 mm off its corners used to come back from `apply` as an exact solid with a record. It is now refused there, and `open_step` opens it as an approximate solid that states the gap.
- **A line off its corners.** An edge's written line must pass its corners within 1 nm for the solid to be exact.
- **One solid of a file.** A step that names a solid with `source_solid` is no longer refused for another solid of the file that has no exact form. `apply_solid` imports one solid by its name, in STEP and IGES. Its `RepairRecord` has the new field `solid`, absent for a whole file, and `rebuild_source` replays it. An `import_step` of a file the caller has opened, whose exact import has no answer, goes on within a tolerance like any other step.
- **The caller's tolerance.** `numerical::import_step` takes up to 0.1 mm for every kind of solid. It used to take more than 0.01 mm for solids of flats only.
- **Bodies that turn exact.** 266 public files that opened as approximate are exact now, so later steps on them try the exact path first. A step that has no exact answer there, or none within the allowance, is built within a tolerance as before. This holds for a cut, a join, a hole, a fillet, a chamfer, a shell, an offset, a mirror and a pattern on a part from a file the caller has opened.
