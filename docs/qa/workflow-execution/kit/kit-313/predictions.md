# KIT-313 predictions for the implementation checks (code half: sections 3, 4, 6)

Written after request (b) was sent and before its results were read (the order of section 6 was not kept for (b): the
request was sent from the implementer's checklist without this file; stated here, not hidden). The validation run of
section 5 is not this file's subject.

Base: staging 1043dd58 (R/ and tests/ equal the tag v0.9.1; 4f8aca08 differs from it by one ledger row only).
Head: branch kit-313.

## (b) the new file tests/testthat/test-kit313-first-pass-cap-and-check.R, base tree plus the file versus head
- Base: every test errors by value, "could not find function" for the new helpers (`ruvFirstPassKeepCount`,
  `ruvFirstPassRankControls`, `ruvFactorDesignCorrelation`, `ruvDesignCorrelation*`, `RUV_FIRST_PASS_PARAMETERS`); the
  tests that use only today's functions with the new arguments (`trxRuvDesignControls` with a share, the lipidomics
  kernel with a share) error with "unused argument" or fail on the missing control-rule name. No test passes on base
  except possibly the T12 guard block, which is inside a test that also reads the new parameters and so fails too.
- Head: all expectations pass, except what an unavailable package skips (`ruv`, `EDASeq`, `RUVSeq`, `edgeR`: any skip is read
  from the table and reported, not counted as a pass).

## (c) dependents, base against head (one process per file, the files that name a changed function)
- Predicted differences, all by design: test-kit129-run-path.R (limpa control rule recorded as `first_pass_least_changed`;
  the transcriptomics first-pass methods sentence names RUVs, not RUVg), test-omic-norm-ruv-design.R (the preset text of the
  first-pass option and its control rule), test-dia-limpa-ruv-rules.R / test-ruv-factor-count.R unchanged (the earlier rule
  name stays accepted), records and marker lists in test-workflow-analysis-record.R and the declaration tests (every RUV
  step now lists `ruv_first_pass_controls`, trx_ruvs also `ruv_first_pass_estimator`).
- Everything else `same`. A dependent that differs and is not in this list is a defect to read, not to excuse.

## (d) R CMD check, base against head
- No new ERROR or WARNING. Possible new NOTE: none expected (new internal functions are `@noRd`, no exported symbol, no
  new Rd). A "no visible binding" note would be a finding.
