//! The boundary between a failed internal check and the caller's request.

use crate::Refusal;

/// The refusal code of a request that an internal check stopped.
///
/// It reports a fault of the kernel, not a property of the caller's shape.
/// Verification tools count it as a crash, never as a geometric refusal.
pub const INTERNAL_FAULT: &str = "kernel.internal-fault";

/// Runs one request and answers a panic inside it with a refusal, so that a
/// failed check does not end the calling program.
///
/// It needs a build whose panics unwind. Where a panic aborts, as on the usual
/// WebAssembly targets, and for a stack overflow or a failed allocation on any
/// target, there is nothing to catch and the program still ends.
///
/// The caller must drop whatever the request was building: a value the panic
/// interrupted may be half made. The panic hook still reports the place, as it
/// would without this guard. It belongs at the edge of a whole step or query.
/// Inside one it would hide a fault from the code that has to be put right.
///
/// It is also where a request that is over comes out ([`crate::tick`]).
/// [`guard_until`] gives it a deadline and [`crate::stoppable`] a cancel flag.
pub fn guard<T>(run: impl FnOnce() -> T) -> Result<T, Refusal> {
    crate::stoppable(None, None, run)
}

/// [`guard`] with the deadline of the caller's decider: every loop inside stops at it.
pub fn guard_until<T>(
    deadline: Option<std::time::Instant>,
    run: impl FnOnce() -> T,
) -> Result<T, Refusal> {
    crate::stoppable(deadline, None, run)
}

/// The refusal that says what a failed check said.
pub(crate) fn fault(panic: &(dyn std::any::Any + Send)) -> Refusal {
    let cause = panic
        .downcast_ref::<String>()
        .map(String::as_str)
        .or_else(|| panic.downcast_ref::<&str>().copied())
        .unwrap_or("no reason was recorded");
    Refusal::new(
        INTERNAL_FAULT,
        format!("a check failed before the result was complete, so nothing was changed: {cause}"),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Decider, current_operation_work, with_operation_budget};

    #[test]
    fn a_failed_check_is_a_refusal_and_the_next_request_runs() {
        let (used, work) = with_operation_budget(10, || {
            let refusal = guard(|| -> u32 {
                Decider::default().charge_work(3).unwrap();
                panic!("three of {}", 4)
            })
            .unwrap_err();
            assert_eq!(refusal.code, INTERNAL_FAULT);
            assert!(refusal.detail.ends_with(": three of 4"));
            assert_eq!(guard(|| 7).unwrap(), 7);
            current_operation_work().used
        });
        // The work before the fault stays charged, and the scope closes as usual.
        assert!(used >= 3);
        assert_eq!(work.used, used);
    }
}
