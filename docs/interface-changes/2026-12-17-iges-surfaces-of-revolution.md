## 2026-12-17: IGES surfaces of revolution

Pieces: 8
Change: `read_iges` reads surfaces of revolution (type 120) under trimmed and bounded surfaces and B-rep faces, as planes, cylinders, spheres, ring tori or exact rational B-spline revolutions, keeping the swept range: a trim outside it is `Unsupported` with the shortfall measured, and a generatrix whose own data disagree is `Unsupported` with the disagreement measured. A face on a surface of revolution takes its side from the surface's parameters, not from its loops' written direction. `IgesRepairOperation::ReconcileConstraints` repairs such a surface on the IGES repair route, and every repair movement is held to the policy's displacement limit, rule T3's cap on rule T4's stored value, the file's resolution, the representation limit and rule T5, then checked by a strict reread and a scratch build. `IgesComponent` gains `repair_refusal`.
Why: Phase 6 P18, case 3806: a spherical cap whose generating arc carries binary noise and whose sweep is a full turn written as a decimal.
Migration: none. Files without a 120 read as before; a file with one that was `Unsupported` may now read, or be refused with a measured reason.
