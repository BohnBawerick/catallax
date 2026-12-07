## 2026-12-07: inertia enclosures for fitted blends

Pieces: 6 (measurement), 2 (shapes)
Change: `catallax_measure::mass_properties` and `catallax_measure::inertia` now cover [supported fitted blends](../pieces/06-measurement.md#fitted-rolling-envelope-blends). `catallax_shapes` adds `RollingEnvelopeDefinition::contact_second_moments_with_work` with `SectorSecondMoments`, `RollingEnvelopeDefinition::section_second` with `SectionSecondMoments`, `RollingEnvelopeDefinition::section_volume_moments` and `RollingEnvelope::contact_band_moments` with `ContactBandMoments`.
Why: [ROADMAP 6.6, P10](../../ROADMAP.md#phase-6-additions-5-dec-2026).
Migration: Callers can consume the tensor from either kernel entry point on supported blends. The [certified recipe interface](../VERIFY-INTERFACE.md#fitted-rolling-envelope-bodies) retains its definition-only contract.
