# KIT-314 Part B, classic proteomics slice: predictions (committed before the run)

Work item: the compute half for classic proteomics: the ids `batch_in_model` and `groups_all_features_batch` in
`PROT_RUV_MODEL_DESIGNS`; the variant `diaNormalizationOperation("declared", batch = TRUE)` declaring `ruv_batch_column`,
selected by `workflowRequestOperation` for the two ids only; `batch_in_model` runs with the skip mode and declares no factors
(`declareProtRuvNoFactors` carrying the column); the combined design takes groups as replicate sets with the limit
`n - rank(X1) - 1` (`ruvFactorCountLimit(batch_residual_df=)`, same refusal class `ruv_k_above_limit`); the DA formula gains
the batch term once (`protRuvBatchFormula`; a respelled batch is refused), after `assertProtRuvBatchEstimable`
(`omicBatchDeclaration`: declared, not aliased, a residual degree of freedom); DA method codes `ruv_batch_trend_robust` and
`ruv_factors_batch_exact_se_trend_robust`; record field `ruv_batch_column` (NA for every existing option);
`RUV_DESIGN_REQUEST_PARAMETERS` gains `ruv_batch_column`; the three record readers test the 0.9.1 field set
(`ruvDesignRecordOutcomes`) and fill the new field NA; the request and settings carry the column.
Exit: the new file below passes on head and fails on base; the merged dependents run (after all three slices) is clean apart from named predictions.

## New file test-kit314-batch-classic.R (8 tests), one file, base against head

| Test | Base | Head |
|---|---|---|
| limit with a batch (8 vs 9) | FAIL (unused argument) | PASS |
| combined factors, k above limit refused, undeclared and aliased refused, no field for today's option | FAIL | PASS |
| combined state: formula `~ 0 + group + W1 + batch`, batch once, respelled refused, method code | FAIL | PASS |
| batch in model: formula, no W, aliased refused, `none` unchanged | FAIL | PASS |
| batch in model DA runs | FAIL | PASS |
| request selects the variant for the two ids only | FAIL | PASS |
| record fields NA, 0.9.1 record reads with NA, DA codes, request parameter | FAIL | PASS |
| per-feature missing-value rule: a feature observed only in control-b1 and treated-b2 samples is listed as not tested (reason "batch not estimable for this feature"), a fully observed one is tested, none lost without missing values | FAIL | PASS |

Predicted: base 0 passed and 8 failed (every test uses a new function or argument; a test with some passing expectations still fails as a test), head 8 passed, 0 failed. Counted as expectations the head figure is what the run reports; I predict no warnings other than the suppressed ones.

## Per-feature missing-value rule (KIT-314.md section 3.3; added in a second commit on the coordinator's instruction)

`ruvBatchInestimableFeatures` (R/func_prot_da_model_stats.R): per observed-sample pattern, a contrast of the DA lies in the row space of the observed rows without the batch columns and does not with them; those features have their values left out of the fit in `runProtRuvModelContrasts(batch_column=)`, so they are rows without statistics, and the DA record gets `da_model$batch_not_estimable` (count, reason "batch not estimable for this feature", ids). Only batch designs pass a batch column; every other DA is unchanged. In the test, PG_00001 is observed in 6 of 12 samples (control b1 and treated b2, where batch and group coincide). Predicted figures: PG_00001 is the one feature lost, 199 are tested. Draft string: "batch not estimable for this feature" (ticket text).

## Dependents (the one run after the three slices)

Every RUV/DA/run-path file the three routes touch, including test-kit129-run-path.R and test-prot-ruv-factors-in-model.R. Predicted: no regression from this slice: today's designs pass identical arguments (new arguments default NULL/FALSE; `RUV_DESIGN_RECORD_FIELDS` grows by one field, so any expectation on `length(RUV_DESIGN_RECORD_FIELDS)` or on `names(ruvDesignRecordFields())` of 18 would change; none is known). A regression in the merged run must be attributable to a slice: it will be matched to the slice whose files the failing test reads.

## Draft strings added (for the owner, VAL-560 F)

Refusal texts in R/func_prot_norm_optimization_helpers.R (`assertProtRuvBatchEstimable`): "the batch cannot be carried in the model: no batch is declared: every sample needs a batch, plate or plex, and at least two different ones" / "...the batch cannot be told apart from the groups [for A and B; ...]" / "...the groups and the batch leave no residual degree of freedom"; (`protRuvBatchFormula`): "the formula ... holds the batch `batch` in a term of its own spelling; write it as `batch` so that the batch is carried once"; (`protRuvBatchModel`): "the model ... leaves no residual degree of freedom on N sample(s); the test is refused". R/utils_workflow_dia_products.R: "the design batch_in_model runs with the skip mode only"; "the batch designs run under their own declaration, with ruv_batch_column = \"batch\""; step reasons "the design batch_in_model: the batch is in the model, no factors".
