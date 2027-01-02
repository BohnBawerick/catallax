# Every step can be stopped

An application can stop any step, and a step that would never end is refused
([how a request ends](../pieces/01-numbers-and-decisions.md#how-a-request-ends-before-it-is-done)).

New in `catallax_numbers`:

- `stoppable(deadline, cancel, run)` runs one request. Give it an `Arc<AtomicBool>` and set that
  from another thread when the user cancels. The call returns within a few milliseconds with
  `Err` and the code `numbers.cancelled`, and its thread is free. What the request was building
  is dropped, and the next one starts as if it had not been.
- An application that already cancels by letting a captured `OperationTask` of the request fail
  changes nothing. Every loop hears that now, where only charges did.
- `guard_until(deadline, run)` is `guard` with a deadline.
- `tick()` is for a loop of your own in a closure that you hand to the kernel.

| Before | Now |
| --- | --- |
| a deadline on the decider was seen where a decision or a charge looked at it | every loop of a recipe step and of opening a file sees it |
| a loop that charges nothing ran on past the allowance | it is refused with `numbers.operation-budget` after half a minute to a minute |
| a step whose exact construction never ended gave no answer | the construction within a tolerance is asked after a quarter of the steps |

Functions called without a guard, such as `weigh_opened`, see the flag and the deadline inside
`stoppable`. A build whose panics abort cannot unwind: there a stopped step ends at its next
charge.
