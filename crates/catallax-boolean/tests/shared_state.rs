//! Worker threads run kernel code ahead of the request's own thread (see
//! docs/RUN-AHEAD.md). Successful work must leave that thread's charges unchanged.
//! A request-failure signal may only prevent publication. Every cell, lock,
//! static and thread-local in the crates they run is
//! listed here with the reason it is safe. A new one fails this test until it
//! has a line: decide which kind it is first.

use std::{collections::BTreeSet, fs, path::Path};

/// Why state a worker can reach cannot change the writer's work.
#[derive(Clone, Copy, Debug)]
enum Kind {
    /// Its fill spends no decision work, so who fills it changes no charge.
    /// Where the fill runs ball or rational arithmetic it is wrapped in
    /// `uncounted_memo`, so who fills it changes no uncharged count either.
    Uncharged,
    /// Its fill is charged; a worker asks `shared_caches()` and leaves it alone.
    Guarded,
    /// A worker has its own: per thread, emptied or replaced for each item.
    PerThread,
    /// Set by the caller or compiled out; no proof is ever stored in it.
    Setting,
    /// Can only invalidate its owning request, never supply or warm a proof.
    RequestFailure,
}

const CRATES: [&str; 7] = [
    "catallax-numbers",
    "catallax-shapes",
    "catallax-topology",
    "catallax-intersect",
    "catallax-boolean",
    "catallax-recipe",
    "catallax-step",
];

// The run-ahead machinery itself: its tables, pool and thread roles.
const MACHINERY: [&str; 2] = ["catallax-numbers/src/ahead.rs", "catallax-step/src/uv.rs"];

const KNOWN: &[(&str, &str, Kind)] = &[
    // The weak token identifies a budgeted writer and stores no proof.
    (
        "catallax-numbers/src/decider.rs",
        "request",
        Kind::Uncharged,
    ),
    // Wide reciprocals are scoped. Small reciprocals belong to the thread.
    // Each logical reciprocal counts the same work on a hit and a fill.
    (
        "catallax-numbers/src/ball.rs",
        "SERIES_RECIPROCALS",
        Kind::Uncharged,
    ),
    // One sum of pi for each precision, for every request. It is not counted,
    // whichever request fills it.
    ("catallax-numbers/src/ball.rs", "PI", Kind::Uncharged),
    // Bounded diagnostic-code storage, never a geometric proof. Every read
    // charges its input bytes before lookup, whether the code is warm or cold.
    (
        "catallax-numbers/src/transfer.rs",
        "STRINGS",
        Kind::Uncharged,
    ),
    // Metadata export installs and restores this mode on its own thread.
    (
        "catallax-numbers/src/transfer/json.rs",
        "NUMBER_METER",
        Kind::PerThread,
    ),
    // A fresh stack-local borrow of the encoder's decider for each JSON value.
    (
        "catallax-numbers/src/transfer/json.rs",
        "decider",
        Kind::PerThread,
    ),
    // Bytes of one JSON value that this encoding scope has still to pay for.
    (
        "catallax-numbers/src/transfer/json.rs",
        "unpaid",
        Kind::PerThread,
    ),
    // Carries only this encoding scope's first refusal, never a cached proof.
    (
        "catallax-numbers/src/transfer/json.rs",
        "refusal",
        Kind::RequestFailure,
    ),
    // Certificates kept on a root. A worker records its cold proofs instead.
    (
        "catallax-numbers/src/algebraic.rs",
        "enclosures",
        Kind::Guarded,
    ),
    // The primes just below 2^62 that modular zero tests use, a fixed table.
    // Its fill is machine-word arithmetic that charges nothing, so who fills
    // it changes no charge and no uncharged count.
    ("catallax-numbers/src/modular.rs", "PRIMES", Kind::Uncharged),
    // The test clock; a thread that has one never uses workers.
    ("catallax-numbers/src/decider.rs", "CLOCK", Kind::Setting),
    // The request's counter and proof caches. A worker's are its own.
    (
        "catallax-numbers/src/operation.rs",
        "ACTIVE",
        Kind::PerThread,
    ),
    // Equality-only ownership tags, never geometry, proof keys or work costs.
    // Concurrent allocation changes the numbers, not whether a task belongs
    // to its originating request. These tags are not in a proof snapshot.
    (
        "catallax-numbers/src/operation.rs",
        "NEXT_REQUEST",
        Kind::Uncharged,
    ),
    (
        "catallax-numbers/src/operation.rs",
        "request",
        Kind::Uncharged,
    ),
    // Each task records privately; prepaid child scopes suspend this journal.
    // A run-ahead record crossing an allowance is marked unrecordable, so its
    // private journal cannot change an adopted cold charge.
    (
        "catallax-numbers/src/operation.rs",
        "RESERVATIONS",
        Kind::PerThread,
    ),
    // One flag per budget scope. Proofs contains only root maps; enter_worker
    // creates a fresh flag instead of implicitly sharing the writer's signal.
    // Field tasks explicitly share their origin's flag: unwind exhausts that
    // request, and charge/affordable/admission then refuse. The guard only sets
    // the same irreversible flag. Neither cell stores a numerical certificate.
    (
        "catallax-numbers/src/operation.rs",
        "aborted",
        Kind::RequestFailure,
    ),
    (
        "catallax-numbers/src/operation.rs",
        "AbortOnPanic",
        Kind::RequestFailure,
    ),
    // A guard on the stack of `uncharged_memo`: the request's own flag, set aside
    // while a shared value is filled, so that a cancel does not fail the fill, and
    // put back after. No other thread reaches the guard.
    (
        "catallax-numbers/src/operation.rs",
        "Held",
        Kind::RequestFailure,
    ),
    // The grouped atomic type import matches the scanner. It is a compiled-out
    // namespace binding, not an additional runtime cell.
    ("catallax-numbers/src/operation.rs", "atomic", Kind::Setting),
    // What can stop the request (`stop.rs`). The counters say when a thread next
    // looks at the clock, and are in no charge. A helper is given the scope of
    // its writer, whose flag and deadline can only end the request.
    ("catallax-numbers/src/stop.rs", "LEFT", Kind::PerThread),
    ("catallax-numbers/src/stop.rs", "CHARGES", Kind::PerThread),
    ("catallax-numbers/src/stop.rs", "PRICED", Kind::PerThread),
    ("catallax-numbers/src/stop.rs", "CAUGHT", Kind::PerThread),
    (
        "catallax-numbers/src/stop.rs",
        "SCOPE",
        Kind::RequestFailure,
    ),
    ("catallax-numbers/src/stop.rs", "atomic", Kind::Setting),
    (
        "catallax-numbers/src/stop.rs",
        "cancel",
        Kind::RequestFailure,
    ),
    ("catallax-numbers/src/stop.rs", "told", Kind::RequestFailure),
    // What the number types have counted on this thread for its installed
    // counter, and whether the count is closed. A worker's is its own, and it
    // reaches the writer only with a record the writer adopts.
    (
        "catallax-numbers/src/operation.rs",
        "ARITHMETIC",
        Kind::PerThread,
    ),
    // The cap decisions the capped attempts open on this thread have put
    // off. A decision is asked by a charge of the thread that put it off, and
    // an item or a worker starts with none.
    (
        "catallax-numbers/src/operation.rs",
        "PENDING",
        Kind::PerThread,
    ),
    (
        "catallax-numbers/src/operation.rs",
        "ROOT_PROOFS",
        Kind::PerThread,
    ),
    (
        "catallax-numbers/src/operation.rs",
        "ROOT_LIST_PROOFS",
        Kind::PerThread,
    ),
    (
        "catallax-numbers/src/operation.rs",
        "ENCLOSURE_PROOFS",
        Kind::PerThread,
    ),
    (
        "catallax-numbers/src/operation.rs",
        "PI_PROOFS",
        Kind::PerThread,
    ),
    // The work-span observer, a development feature over the work profile,
    // which turns workers off. It keeps clocks and numbers, never a proof.
    (
        "catallax-intersect/src/lib.rs",
        "jet_generations",
        Kind::Setting,
    ),
    ("catallax-numbers/src/work_span.rs", "ACTIVE", Kind::Setting),
    (
        "catallax-numbers/src/work_span.rs",
        "IN_MEMO_FILL",
        Kind::PerThread,
    ),
    (
        "catallax-numbers/src/work_span.rs",
        "INSTANCES",
        Kind::Setting,
    ),
    ("catallax-numbers/src/work_span.rs", "STATE", Kind::Setting),
    // The work profile, a development feature that turns workers off.
    ("catallax-numbers/src/profile.rs", "ROWS", Kind::Setting),
    ("catallax-numbers/src/profile.rs", "FRAMES", Kind::Setting),
    ("catallax-numbers/src/profile.rs", "SECTIONS", Kind::Setting),
    // Construction metadata of an expression node.
    ("catallax-numbers/src/real.rs", "coarse", Kind::Uncharged),
    ("catallax-numbers/src/real.rs", "rational", Kind::Uncharged),
    ("catallax-numbers/src/real.rs", "ZERO", Kind::Uncharged),
    ("catallax-numbers/src/real.rs", "ONE", Kind::Uncharged),
    (
        "catallax-numbers/src/real.rs",
        "NEGATIVE_ONE",
        Kind::Uncharged,
    ),
    // The operation log belongs to the thread that asked for it.
    ("catallax-numbers/src/trace.rs", "LOG", Kind::PerThread),
    // A path is a thread-local label, reset between recording scopes and
    // restored across nested spans. Reading or writing it spends no work;
    // a worker's label cannot reach the writer or change a kernel decision.
    ("catallax-numbers/src/trace.rs", "PATH", Kind::PerThread),
    // The list of what work on a copy read. Writing it spends no decision
    // work, and the work never reads it back: the writer checks it afterwards.
    ("catallax-numbers/src/watch.rs", "list", Kind::Uncharged),
    (
        "catallax-numbers/src/ball/pi_constant.rs",
        "VALUE",
        Kind::Uncharged,
    ),
    // Each pair-search cell installs a fresh journal and the same immutable
    // committed-level snapshot. Scope exit restores the prior item; private
    // records become shared only after the coordinator adopts the whole level.
    (
        "catallax-shapes/src/rational_patch/pair/reuse.rs",
        "PENDING",
        Kind::PerThread,
    ),
    // A spline's value net and the points of the numbers its file states, made
    // on first use by exact arithmetic run uncounted, with no decision.
    ("catallax-shapes/src/bspline.rs", "value", Kind::Uncharged),
    (
        "catallax-shapes/src/bspline/curve.rs",
        "value",
        Kind::Uncharged,
    ),
    (
        "catallax-shapes/src/bspline/controls.rs",
        "points",
        Kind::Uncharged,
    ),
    // The empty model that new ones are copies of. Making it decides nothing.
    ("catallax-topology/src/model.rs", "EMPTY", Kind::Uncharged),
    // A spline's derivative nets, made from its value net on first use by
    // exact arithmetic run uncounted, with no decision.
    (
        "catallax-shapes/src/bspline.rs",
        "derivatives",
        Kind::Uncharged,
    ),
    // The same for a curve.
    (
        "catallax-shapes/src/bspline/curve.rs",
        "derivatives",
        Kind::Uncharged,
    ),
    (
        "catallax-shapes/src/rational_patch.rs",
        "normal",
        Kind::Uncharged,
    ),
    // The controls and span polynomials of a patch that names what they are
    // written out from: exact arithmetic without a decision, and uncharged.
    (
        "catallax-shapes/src/rational_patch.rs",
        "value",
        Kind::Uncharged,
    ),
    // A one-span patch's control-net hull in hardware intervals, from each
    // value's cached enclosure: no decision and no ball or rational
    // arithmetic.
    (
        "catallax-shapes/src/rational_patch.rs",
        "hull",
        Kind::Uncharged,
    ),
    // An exact check of the atlas's own source with a fresh decider, run in
    // `uncounted_memo`; it reads no request state.
    (
        "catallax-shapes/src/rational_atlas.rs",
        "revolution",
        Kind::Uncharged,
    ),
    // Filling the spans is charged: the writer fills one cell, workers the other.
    (
        "catallax-shapes/src/rational_patch.rs",
        "beziers",
        Kind::Guarded,
    ),
    (
        "catallax-shapes/src/rational_patch.rs",
        "ahead_beziers",
        Kind::Guarded,
    ),
    // A refined pair trace piece's polynomials in double intervals. The
    // fill only converts rationals, in uncounted_memo.
    (
        "catallax-shapes/src/rational_patch/pair/trace.rs",
        "intervals",
        Kind::Uncharged,
    ),
    // Space boxes round a pair trace piece's tube panels. The fill only
    // encloses, in uncounted_memo.
    (
        "catallax-shapes/src/rational_patch/pair/trace.rs",
        "side_boxes",
        Kind::Uncharged,
    ),
    // Coefficient balls of a pair trace piece's polynomials, per precision.
    // The fill only converts rationals to balls, in uncounted_memo.
    (
        "catallax-shapes/src/rational_patch/pair/trace.rs",
        "compiled",
        Kind::Uncharged,
    ),
    // Points a patch or a section branch has placed in its parameters.
    // Placing one is charged: only the writer keeps and reads the list.
    (
        "catallax-shapes/src/rational_patch.rs",
        "writer",
        Kind::Guarded,
    ),
    // A fitted strip's chart supports. Building one is charged: the writer
    // fills one cell, workers the other.
    (
        "catallax-shapes/src/spline_fillet/numerical_support.rs",
        "built",
        Kind::Guarded,
    ),
    (
        "catallax-shapes/src/spline_fillet/numerical_support.rs",
        "ahead",
        Kind::Guarded,
    ),
    // The spline pair search's equations and nets. The request's own thread
    // fills them before each level; a worker asks and leaves them alone.
    (
        "catallax-shapes/src/rational_patch/pair.rs",
        "equations",
        Kind::Guarded,
    ),
    // Prepared beside the equations under the same writer-only guard.
    (
        "catallax-shapes/src/rational_patch/pair.rs",
        "correlated_fields",
        Kind::Guarded,
    ),
    (
        "catallax-shapes/src/rational_patch/pair/net.rs",
        "children",
        Kind::Guarded,
    ),
    (
        "catallax-shapes/src/rational_patch/pair/net.rs",
        "derived",
        Kind::Guarded,
    ),
    (
        "catallax-shapes/src/rational_patch/pair/net.rs",
        "exact_box",
        Kind::Guarded,
    ),
    (
        "catallax-shapes/src/rolling_envelope.rs",
        "grid",
        Kind::Guarded,
    ),
    (
        "catallax-shapes/src/rolling_envelope.rs",
        "moments",
        Kind::Guarded,
    ),
    (
        "catallax-shapes/src/rolling_envelope.rs",
        "band_moments",
        Kind::Guarded,
    ),
    (
        "catallax-shapes/src/rolling_saddle.rs",
        "grid",
        Kind::Guarded,
    ),
    (
        "catallax-shapes/src/rolling_saddle.rs",
        "turns",
        Kind::Uncharged,
    ),
    (
        "catallax-shapes/src/store.rs",
        "EquationCells",
        Kind::Uncharged,
    ),
    // The binary64 form of a curve or a surface. Every reader is charged its
    // price where it asks, and the fill is an `uncharged_memo`.
    ("catallax-shapes/src/store.rs", "CurveCell", Kind::Uncharged),
    (
        "catallax-shapes/src/store.rs",
        "SurfaceCell",
        Kind::Uncharged,
    ),
    // The surface of one edge's gap search, which lives and dies in that
    // search. Its owner charges what it has read.
    (
        "catallax-topology/src/numerical/gap/lift.rs",
        "controls",
        Kind::PerThread,
    ),
    (
        "catallax-topology/src/numerical/gap/lift.rs",
        "read",
        Kind::PerThread,
    ),
    // A face as one check of a body reads it: its places are found when they are
    // asked for, and the reading ends with the check. The count
    // of what a line looked at is charged by whoever drew the line.
    ("catallax-topology/src/lines.rs", "looked", Kind::PerThread),
    ("catallax-topology/src/region.rs", "spots", Kind::PerThread),
    // Local to one moment computation, never shared.
    (
        "catallax-shapes/src/rolling_envelope/moments.rs",
        "known",
        Kind::PerThread,
    ),
    // Run-ahead workers skip these charged per-span row caches and invalidate
    // their records; the request thread alone reads and fills them.
    (
        "catallax-shapes/src/tessellation/rational.rs",
        "position_row",
        Kind::Guarded,
    ),
    (
        "catallax-shapes/src/tessellation/rational.rs",
        "previous",
        Kind::Guarded,
    ),
    (
        "catallax-shapes/src/tessellation/rational.rs",
        "derivative_rows",
        Kind::Guarded,
    ),
    // Computing the second differences and their hulls spends decision work.
    (
        "catallax-shapes/src/tessellation/rational.rs",
        "quadratic_hulls",
        Kind::Guarded,
    ),
    ("catallax-intersect/src/chart.rs", "balls", Kind::Guarded),
    // Uncharged for a rational constant; guarded where an enclosure fills it.
    ("catallax-intersect/src/chart.rs", "interval", Kind::Guarded),
    // A numerical spine's solved stations. A worker fills its own map
    // (shared_caches), so the request's charges stay its own.
    (
        "catallax-shapes/src/spline_fillet/numerical.rs",
        "solved",
        Kind::Guarded,
    ),
    ("catallax-intersect/src/lib.rs", "jets", Kind::Guarded),
    ("catallax-intersect/src/lib.rs", "program", Kind::Uncharged),
    // A plan hit skips sign decisions. Each thread has its own plans, and a
    // recorded computation that reads them is dropped.
    ("catallax-intersect/src/pair.rs", "PLANS", Kind::PerThread),
    // Pure rational arithmetic, never charged.
    ("catallax-intersect/src/solve.rs", "BASES", Kind::Uncharged),
    (
        "catallax-intersect/src/span_hull.rs",
        "controls",
        Kind::Guarded,
    ),
    // Immutable input faces only. Patch nets use hardware intervals; plane
    // boxes wrap isolated endpoint arithmetic in uncounted_memo.
    (
        "catallax-boolean/src/graph.rs",
        "FaceFilters",
        Kind::Uncharged,
    ),
    ("catallax-step/src/fit.rs", "WEIGHTS", Kind::Uncharged),
    // A spline's spans in groups, their Bezier pieces and the halves of those, in
    // binary64, with how far the slopes of each turn. The fill makes no decision
    // and runs no exact arithmetic.
    (
        "catallax-shapes/src/binary64/net.rs",
        "slopes",
        Kind::Uncharged,
    ),
    (
        "catallax-shapes/src/binary64/nearest.rs",
        "slopes",
        Kind::Uncharged,
    ),
    (
        "catallax-shapes/src/binary64/net.rs",
        "tree",
        Kind::Uncharged,
    ),
    (
        "catallax-shapes/src/binary64/net.rs",
        "piece",
        Kind::Uncharged,
    ),
    (
        "catallax-shapes/src/binary64/nearest.rs",
        "halves",
        Kind::Uncharged,
    ),
    // The refusal one export keeps in case its general writer has no answer. It
    // is made by a check that ran and was charged in any case, and set once.
    (
        "catallax-step/src/export.rs",
        "cut_refusal",
        Kind::Uncharged,
    ),
    // Which faces of a body meet at each edge and vertex. Reading the handles
    // makes no decision and runs no arithmetic.
    (
        "catallax-topology/src/model/incidence.rs",
        "Incidences",
        Kind::Uncharged,
    ),
];

const MARKERS: [&str; 9] = [
    "Mutex<",
    "RwLock<",
    "OnceLock<",
    "LazyLock<",
    "OnceCell<",
    "RefCell<",
    "Cell<",
    "Atomic",
    "static mut ",
];

// The name a line declares: a static, a field or a tuple struct.
fn declared(line: &str) -> Option<&str> {
    let line = line.trim_start();
    // Any restricted visibility, such as pub(crate) or pub(in path).
    let line = line
        .strip_prefix("pub(")
        .and_then(|rest| rest.split_once(") "))
        .map_or(line, |(_, after)| after);
    let line = line.strip_prefix("pub ").unwrap_or(line);
    let line = line.strip_prefix("static ").unwrap_or(line);
    let line = line.strip_prefix("mut ").unwrap_or(line);
    let line = line.strip_prefix("struct ").unwrap_or(line);
    let end = line.find([':', '('])?;
    let name = &line[..end];
    (!name.is_empty() && name.chars().all(|c| c.is_alphanumeric() || c == '_')).then_some(name)
}

fn scan(root: &Path, dir: &Path, found: &mut BTreeSet<(String, String)>) {
    let mut entries: Vec<_> = fs::read_dir(dir)
        .unwrap()
        .map(|entry| entry.unwrap().path())
        .collect();
    entries.sort();
    for path in entries {
        let name = path.file_name().unwrap().to_string_lossy().into_owned();
        if path.is_dir() {
            if name != "tests" {
                scan(root, &path, found);
            }
            continue;
        }
        if !name.ends_with(".rs") || name == "tests.rs" {
            continue;
        }
        let file = path
            .strip_prefix(root)
            .unwrap()
            .to_string_lossy()
            .replace('\\', "/");
        if MACHINERY.contains(&file.as_str()) {
            continue;
        }
        let text = fs::read_to_string(&path).unwrap();
        let lines: Vec<&str> = text.lines().collect();
        for (index, line) in lines.iter().enumerate() {
            // Unit tests at the end of a file keep what state they like.
            if line.trim() == "#[cfg(test)]"
                && lines
                    .get(index + 1)
                    .is_some_and(|next| next.trim_start().starts_with("mod "))
            {
                break;
            }
            if line.trim_start().starts_with("//") {
                continue;
            }
            if MARKERS.iter().any(|marker| line.contains(marker))
                && let Some(name) = declared(line)
            {
                found.insert((file.clone(), name.to_string()));
            }
        }
    }
}

#[test]
fn every_shared_cell_a_worker_can_reach_is_accounted_for() {
    let crates = Path::new("..");
    let mut found = BTreeSet::new();
    for name in CRATES {
        scan(crates, &crates.join(name).join("src"), &mut found);
    }
    let known: BTreeSet<(String, String)> = KNOWN
        .iter()
        .map(|(file, name, _)| (file.to_string(), name.to_string()))
        .collect();
    let unlisted: Vec<_> = found.difference(&known).collect();
    assert!(
        unlisted.is_empty(),
        "state a run-ahead worker can reach, with no reason listed here: {unlisted:?}. \
         If filling it spends decision work, guard it with catallax_numbers::shared_caches() \
         (docs/RUN-AHEAD.md, section 4). If its fill is not charged and runs ball or rational \
         arithmetic, wrap the fill in catallax_numbers::uncounted_memo. Then add it to KNOWN."
    );
    let gone: Vec<_> = known.difference(&found).collect();
    assert!(
        gone.is_empty(),
        "listed here but no longer in the source: {gone:?}"
    );
    // Every kind is in use; a list of one kind would mean the scan is blind.
    for kind in [
        Kind::Uncharged,
        Kind::Guarded,
        Kind::PerThread,
        Kind::Setting,
        Kind::RequestFailure,
    ] {
        assert!(
            KNOWN
                .iter()
                .any(|(_, _, other)| std::mem::discriminant(other) == std::mem::discriminant(&kind)),
            "{kind:?}"
        );
    }
}
