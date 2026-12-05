# KIT-309 predictions (committed before any run)

Base for every pair: staging 1198b7f4 (KIT-308 merged). Head: the commit of this file's parent chain on branch kit-309.

## New file tests/testthat/test-kit309-lipid-metab-app-route.R, base tree plus the file versus head
Head: every expectation passes. (If a test of this file fails on head by test mechanics with no result, VAL-54 allows a fix and re-run; a failing value is the ticket's one correction.)

Base: fails by value in T1 and T2 (lipid and metab: the listed rows and `model$ruv_df_adjustment` absent on the app route, p-values equal the unadjusted ones), T3 (no refusal on the app route), T4 (`omicsLegacyRuvDaAdjustment` does not exist: error), T5a (the indirect branch, `empty` = TRUE, loses the ids; the direct branch passes), T6 (the three untested proteins are not rows), T7 (the wrappers: no message, no rows), T8 (no full stop). T2's no-record comparison and T3's no-record call pass on base.

## Modified files (head versus base's own version of the file)
test-kit308-ruv-uncorrected-not-tested: head passes; the base file is its own and passes: `same`.
test-kit307-ruv-control-list-lines: head passes (label lower-case); base `same`.

## Dependents (base 1198b7f4 versus head)
`same`: test-kit303-applied-k-record, -legacy-da-adjustment, -entry-points, -dia-store, test-kit200-prot-da-no-value-proteins, test-kit196-da-no-value-features, test-kit174-ruv-grouping, test-omic-gui-config, test-kit289-failure-notice-hints, test-prot-05b-norm-module-contracts, test-kit244-limpa-pass-through, test-prot-limpa-da-helpers-direct-shared, test-dia-limpa-ruv-rules, test-kit273-limpa-ruv-delivery, test-omic-norm-ruv-design, test-workflow-omics-da-contrasts, test-kit128-da-assay-failure, test-kit128-tech-reps-lipid-metab, test-kit201-treat-moderation, test-workflow-lipid-declarations, test-workflow-analysis-record, test-kit242-normalisation-fallback, test-kit224-ruv-feature-levels, test-kit221-da-several-comparisons, test-kit249-prot-da-qvalue-fallback, test-prot-da-compat-shared, test-omic-da-module, test-lipid-02b-da-module-contracts.
`message-changed` (expected): test-omic-norm-module (the stored HTML digest of the label: case of "one").
test-kit129-run-path: same, keeping its known pre-existing failure group (trx_edge_12 corpus manifest hash), identical on both.
Not predicted to move by reading, and the one place where a surprise is possible: test-workflow-omics-da-contrasts and test-kit128-* (the per-contrast route with no recorded correction must be byte-identical: identity unchanged when k is 0 and no ids).

## R CMD check
No new finding against base.
