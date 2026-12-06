# KIT-321 outcome

Final head `2c50152cb` (code unchanged since `150da8e6e`; later commits are test code). Ticket r0.2 sha256 69181e54965e2829755c9efe70d6609110b7b28d04562c83c7c34fa5900e5d52 (r0.2 as first written: 0daea57f...; the F-2 note was added after).

## What shipped
In a session without a runner an automatic request computes the cheap part and records the stage whose shuffle part is skipped (`normData$ruv_diagnostics_pending`); the panel shows `diag_compute_pending` and the one Compute control; Compute computes the shuffle part of that stage with `requested = TRUE` after a notice handed to the browser first (`onFlushed`), and clears the pending stage only when a shuffle part is delivered without a message. A press queued during the compute computes nothing. A new head clears pending. Compute is offered after `timed_out` in both session types (and not twice when pending is set). Managed path unchanged. Strings only in `omicGuiRuvTexts`, numbers through the formatter. NEWS line added.

## Stated limits and divergences
- The unmanaged Compute has no time limit and cannot be stopped (managed worker 1,800 s); 782 s measured at 20,000 x 100.
- Divergence from conventions/R-shiny.md (ExtendedTask) recorded in the module header, under the existing-code scope rule.
- Records: an unmanaged session's record holds no D3, D4 or D8 until Compute is pressed, and then a `requested = TRUE` shuffle product.
- KIT-317 F-2: `ruvDiagWithDeadline` is reached only from the shuffle part of `computeRuvDiagnostics`, never in an unmanaged session until the analyst's Compute, which passes NULL seconds (no limit set or cleared); asserted in A2. Residual: the managed worker's automatic shuffle still uses it (wrapper unchanged).

## Evidence
See runs.tsv, spend.tsv. Dependents: 12 same, 4 message-changed as predicted, no new failure. R CMD check identical to base.

## Stored references moved (VAL-410 re-record; already failing on both sides, message-changed only; never edited)
- test-omic-norm-module.R: (b) lipid and metab RUV skip and ITSD off; (b) lipid and metab RUV manual; (b, c) lipid and metab RUV automatic.
- test-trx-norm-module.R: (b-trx) in process automatic run then reset; manual run (k 2, 10 %).
- test-omic-da-module.R: (b) in process trx_refusals, trx_main.
- test-omic-summary-module.R: (b) trx_main, trx_technical.
