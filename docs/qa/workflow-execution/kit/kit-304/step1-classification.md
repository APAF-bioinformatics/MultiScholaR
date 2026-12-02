# KIT-304 step 1 (read, no R): which tests read the new default

Grep at the base `cf61aea46` over `tests/testthat` for the UI builders, request builders and gate readers of the ticket's
section 3.4 (85 files), split by whether the file sets `MultiScholaR.ruv_design_panel` itself (OPT) or not.

- OPT files (the option set explicitly, TRUE or FALSE; unaffected by the default, except five NULL spellings re-spelled FALSE in the
  tests-only commit): test-kit129-run-path.R (:131, :136, :141, :146), test-omic-norm-ruv-design.R (:646 and the DA html(NULL) at
  :1056), and test-kit174, 196, 200, 224, 255, 257, 264, 274, test-ruv-control-anova-grouping, test-trx-da-without-ruv,
  test-integration-input-lipid-metab, test-module-ci-trx-summary.
- Files that render the proteomics or transcriptomics norm or DA UI without the option, whose pinned text moves or may move:
  test-omic-norm-module.R (:171 trx norm html digest; :109, :140 lipid and metab do not move), test-omic-da-module.R (:329 and the
  trx DA digest, frozen captures), test-module-ci-trx-norm.R, test-module-ci-prot-norm.R, test-prot-05b/05c/05d, test-trx-norm-module.R.
- Label pins: test-omic-gui-config.R (:1088, :2062), test-kit294-lipid-metab-ruv-default.R (:31, :33): edited in the tests-only commit.
- Lanes: helper-gui-entry.R (scoped option at the lane runner) and helper-e2e-browser.R (launch functions); the GUI-entry lanes must not move.
- Not run, classified consumers: tests/testthat/helper-e2e-browser.R:1417, :1462, :1480 (explicit Skip); docs/qa/workflow-execution/kit/kit-237/
  journey-route-omics.R:433-444 and journey-route-lfq.R:412-413; tools/profiling/workflow_kit_driver.R:263-288, :626, :775 and
  workflow_checkpoint_dia_driver.R:1877.
- The remaining files of the 85 (enrichment, import, summary, session, record files) do not render the changed tabs; they are not run
  (budget); the R2 file list is the 42 of predictions-r2.tsv.
