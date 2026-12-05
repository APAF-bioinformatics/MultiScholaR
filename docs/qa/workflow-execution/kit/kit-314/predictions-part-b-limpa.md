# KIT-314 Part B, DIA with limpa slice: predictions (committed before the run)

Work item: the compute half for the limpa route: a variant of the declared-rules carrier,
`diaRuvCovariatesOperation("declared", batch = TRUE)`, declaring `ruv_design` and `ruv_batch_column`, selected by
`workflowRequestOperation` (batch ids only, on the carrier's own selector `ruv_control_rule`); `diaRuvCovariatesByRuleKernel`
gives `batch_in_model` a state that declares the batch and no W (k = 0, mode none, `ruv_k_rule` NA so that the DA method code
follows), and `groups_all_features_batch` the all-features factors with the limit n - rank([groups, batch]) - 1
(`computeDiaRuvCovariatesByRule`, same `ruv_k_above_limit`); the dpcDE formula gains the `batch` term once
(`protRuvBatchModel`), after the declared batch is checked estimable at DA time; the per-feature missing-value rule
(KIT-314.md 3.3) with `ruvBatchInestimableFeatures` on the DPC observation counts: a feature that loses estimability leaves the
fit, is a row without statistics and is listed in `da_model$batch_not_estimable` with the reason "batch not estimable for this
feature"; DA method codes `dpcde_ruv_batch` and `dpcde_ruv_factors_batch_exact_se`; request settings carry the column
(`protNormDiaRuvDesignRules`, `diaRuvCovariatesRequestParameters`); the record writer reads the design and the column from the step's parameters.
Exit: the new file below passes on head and fails on base; the merged dependents run is clean apart from named predictions.

## New file test-kit314-batch-limpa.R (4 tests), base against head

| Test | Base | Head |
|---|---|---|
| carrier variant declares the two parameters for the batch ids only; rules and mode of the settings | FAIL | PASS |
| combined limit and refusals (k 9 above the limit, undeclared, aliased) | FAIL | PASS |
| kernel: combined state has W1 and the column; batch alone has k 0, no W, the column; DA codes | FAIL | PASS |
| DA: formula `~ 0 + group + batch`, PG_00001 (counted observed only in control-b1 and treated-b2 samples) listed not tested with the reason, PG_00002 tested (limpa::dpcDE mocked by limma::lmFit on E, as test-kit221) | FAIL | PASS |

Predicted: base 0 passed, 4 failed; head 4 passed, 0 failed. The last test skips when limpa is not installed; on the runner it is installed (predicted: not skipped).

## Dependents (the one run after the three slices)

As for the classic slice: every file the routes touch, including test-kit129-run-path.R, test-dia-limpa-ruv-rules.R and
test-kit273-limpa-ruv-delivery.R. Predicted: no regression from this slice (new arguments default NULL/FALSE; the DA's new branches need a declared `ruv_batch_column`). A regression is attributed to the slice whose code the failing test reads.

## Draft strings added (for the owner, VAL-560 F)

The refusal and reason texts of the classic slice are reused. New: "the design batch_in_model: the batch is in the model, no factors" (the limpa step's reason); "batch not estimable for this feature" (ticket text).
