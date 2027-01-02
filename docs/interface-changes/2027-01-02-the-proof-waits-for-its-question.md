# The proof waits for its question

Opening a STEP file no longer proves its bodies exact. The first question that hangs on it
does, for the whole file ([opening a file](../pieces/08-step-import-repair.md#opening-a-file)).

| Before | Now |
| --- | --- |
| `open_step` proved bodies with what the caller's allowance had left, and charged for it | the proof has an allowance of its own, for which nobody is charged. A body can be exact now that was not before because the opening had used up the work |
| `OpenedStep::solid` of an exact body had no measured gaps | it has them, like any body: it is for a view. `followed`, weights, edits and exports take an exact body as its file writes it, as before |
| `OpenedStep::checked_upgrade_work_used` | gone. `write_work_used` is the work of writing the bodies to the model |
| a file opened with a small allowance had its bodies unproved | `OpenedStep::unproved` gives the file so |

A caller that wants the time of the proof off its first question asks `exact` on a thread of
its own after opening. An `OpenedStep` is shared between threads, and its proofs are made once.
