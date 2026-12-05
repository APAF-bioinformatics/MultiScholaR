# KIT-314 Part B, transcriptomics slice: predictions (committed before the run)

Work item: the compute half for transcriptomics: the ids `batch_in_model` and `groups_all_features_batch` in `TRX_RUV_DESIGNS`
(`TRX_RUV_DESIGNS_WITHOUT_FACTORS` = none and the batch alone: no k, no factors); a variant of `trx_ruv_grid`
(`trxRuvGridOperation(binding, "declared", batch = TRUE)`) declaring `ruv_batch_column`, selected by `workflowRequestOperation`
for the two ids only; `trxChooseRuvDesign(batch_column=)` checks the batch estimable (`assertProtRuvBatchEstimable`) and, for the
estimated and separation k rules, limits k by n - rank(X1) - 1 (`ruvFactorCountLimit(batch_residual_df=)`); `trxRuvFactors(batch_column=)`
refuses a k above it with `ruv_k_above_limit`; the RUVs state declares the batch in `args$ruvBatchDeclaration` (cleared for every
other declared design); the DA formula is `~ 0 + group + W_1.. + batch` (`trxDaFormula(design, batch_column)`, read by the realised
formula, the preflight and the replay check from that declaration; a state without it is unchanged); record field
`ruv_batch_column` and DA method codes `edger_qlf_batch`, `edger_qlf_factors_batch_in_model`; the tab's settings and the request
carry the column. **Per-feature missing-value rule (KIT-314.md 3.3):** transcriptomics counts hold no missing value
(`validateTrxCounts` refuses NA), so no feature can lose estimability to the batch and the rule has no case; it is not coded here
and the test states this (NA refused; `ruvBatchInestimableFeatures` on complete counts returns none). This is a stated difference
from the proteomics routes, for the coordinator's decision if a zero count is to count as not observed (it is not missing in edgeR).

## New file test-kit314-batch-trx.R (6 tests), base against head

| Test | Base | Head |
|---|---|---|
| design choice: k 0 and the column for the batch alone, combined k 1, undeclared and aliased refused, earlier design unchanged, canonical parameters | FAIL | PASS |
| factors limited by n - rank - 1 (k 9 refused with `ruv_k_above_limit`; without the batch k 9 is not refused for that reason); skips if RUVSeq or EDASeq are absent | FAIL | PASS |
| DA formula with and without the batch term | FAIL | PASS |
| edgeR fit takes `batchb2` (3 design columns); skips if edgeR is absent | FAIL | PASS |
| request selects the variant for the two ids only | FAIL | PASS |
| DA method codes; NA counts refused; no feature lost on complete counts | FAIL | PASS |

Predicted: base 0 passed and 6 failed; head 6 passed, 0 failed (RUVSeq, EDASeq and edgeR are installed on the runner, so no skip).

## Dependents (the one run after the three slices)

Every RUV/DA/run-path file the three routes touch, including test-kit129-run-path.R and the transcriptomics RUV and DA files
(test-trx-ruv*, test-trx-da*). Predicted: no regression from this slice (new arguments default NULL; `trxDaFormula` returns the same
string for every state that declares no batch; `trxCanonicalRuvDesignParameters` returns the same five names unless a column is given).
A regression is attributed to the slice whose code the failing test reads.

## Draft strings added (for the owner, VAL-560 F)

R/func_trx_ruv.R: "%d runs in %d groups and the batch leave a residual degree of freedom for at most %d factor(s)". R/utils_workflow_trx_declarations.R:
"the batch designs run under their own declaration, with ruv_batch_column = \"batch\""; "the declared batch is not a column of the design"; the step reason "the design batch_in_model: the batch is in the model, no factors". Refusal texts of `assertProtRuvBatchEstimable` as in the classic slice.
