## 2026-12-17: IGES trim gaps closed on the repair route

Pieces: 8
Change: `IgesRepairOperation::CloseTrimGaps` closes gaps between trim pieces of an IGES component by moving every piece end of a gap to the one point where the written curves can meet, extending or trimming line pieces along themselves and updating every use of a shared piece. Two feasible points, or none, refuse the component. Each moved piece is recorded as an edge movement and each moved point as a vertex movement, held to the same ledger as other repairs, with rule T5 checked for moved pieces and vertices.
Why: Phase 6 P18, case 3845: a segment shared by two faces stops 0.01 mm short of the box corner where every other piece meets.
Migration: none. Strict reading and the other operations are unchanged.
