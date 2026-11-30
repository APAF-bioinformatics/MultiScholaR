# KIT-290: the sentence for a step result above the handoff bound, a DRAFT for the owner's wording pass (VAL-41, row QC-8)

Shown after "Error applying <step>: " in the error notice of a step run on the managed worker (every omic), only when the worker's
own error contains the fixed text "bounded immutable metadata" (the abort of `writeWorkflowExecutionMessage`, `R/utils_workflow_execution.R`).
The code holds the sentence in `workflowManagedFailureText`; the test `tests/testthat/test-kit290-worker-result-write-failure.R` pins it
(`kit290Text`). The receipt's `error` and the worker's handoff keep the technical text.

| Id | Cause | Old (WP-4) | New (draft) |
|---|---|---|---|
| WP-10 | the step's result is larger than 8 MiB (8,388,608 bytes, `object.size` of the handoff) | "the step's process stopped before it finished (for example, the computer ran out of memory or the process was closed). Its result was not saved. Press the button again; if it stops again, the application's log has the details." | "the step finished, but its result is larger than the 8 MiB that one step can hand back to the application, so it was not saved. Running it again on the same data gives the same result, so pressing the button again will not help." |

Cause cell, recorded limitation: the same technical text is raised when a result holds a mutable owner (an environment or a function), which is a code
defect and not a size problem; the sentence would then say "larger than 8 MiB" wrongly. In-process adapter tests would catch such a result.

Open items for the owner: (a) the unit word (8 MiB; KIT-283 writes "MiB", KIT-252 WP-1 writes "GB" for a binary cap); (b) whether to add a remedy (for data with very
long protein identifiers none exists in the window); (c) the sentence does not point to the application's log, because the Log Output panel does not hold the worker's reason.
Other write errors (a failed rename, a full disk) keep the WP-4 sentence.
