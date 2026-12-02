# KIT-308 predictions (committed before any run; VAL-525, VAL-526)

Change: the features RUV-III-C cannot correct (all missing after `ruvIIICCorrect`) are recorded in
`args$ruv_correction_applied$uncorrected_features` by the four RUV steps, added to the legacy test's matrix as rows without values
(so they are not tested and are returned as rows without statistics, KIT-196/KIT-200) and listed in `ruv_df_adjustment$not_tested`;
the manual RUV record shows the applied k; the control list box label, a count line under it, and an app-only hint after a
"nothing matched" refusal (VAL-526).

## New file tests/testthat/test-kit308-ruv-uncorrected-not-tested.R (8 tests), base tree plus the file versus head

Head: every expectation passes.

Base: fails by value in T1 (no `uncorrected_features`, the four ids absent from the table), T3 for lipid and metabolite (listed rows
and `not_tested` absent), T4 (the reader `ruvRecordedUncorrected` does not exist: error), T5 (provenance `not_set`, value NULL),
T6 (label text), T7 and T8 (functions do not exist: error). T2 passes on base only where it does not use the new reader (it calls
it: error on base). The "other features unchanged" expectations of T1 and T3 are the invariants: they compare against the same test
without the listed rows and are predicted to hold on head.

## Dependents (base 7c41f74c versus head)
test-kit303-applied-k-record, test-kit303-legacy-da-adjustment, test-kit303-entry-points, test-kit303-dia-store, test-kit200-prot-da-no-value-proteins,
test-kit196-da-no-value-features, test-kit307-ruv-control-list-lines (T5 updated: base fails by value, head passes), test-omic-norm-module,
test-workflow-analysis-record, test-omic-norm-ruv-design, test-kit129-run-path, test-omic-gui-config: verdict `same` for each, except
test-kit307-ruv-control-list-lines T5 (label text, the one predicted difference). test-kit129-run-path keeps its one known
pre-existing failure group (trx_edge_12 corpus manifest hash, identical on both).

## R CMD check
No new finding against base.
