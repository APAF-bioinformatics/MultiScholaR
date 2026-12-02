# KIT-305 repair pass: predictions (committed before any run)

Code head: the commit that adds this file (the R tree is that of 93f8668f plus nothing). Base: cf61aea46. Base tree plus the
test file: branch kit-305-basetest. VAL-54: instrument fix 2 of 3 is this pass's test rewrite (audit I04).

1. New file, head: every row passes (T1-T4 x metab/lipid x in_process/managed, T5, T6, T6b, T7, T7b, T8 x 2 omics, T9).
2. New file, base tree plus file: fails by value in T1-T4 (flags, status stays complete, no sentence, Skip commits, Apply and
   export not refused), T6b (flags kept, no sentence), T8 (the DA is not refused), T9 (no sentence, status complete). Passes
   on base: T5, T6, T7. T7b is skipped on base (the function is new).
3. Dependents (the original 33 files and the six the audit lists: test-kit252-managed-failure-text.R,
   test-workflow-omics-application-reads.R, test-workflow-omics-worker.R, test-omic-norm-ruv-design.R, test-omic-da-module.R,
   test-omic-summary-module.R): no difference by test between base and head. Reasons: the changed lines run only after a failure of a run that asked for
   RUV and has not delivered its RUV result; KIT-252 G3 and "E1a in a chain" fail in the RUV action of the managed lipidomics
   chain, so they reach the changed path: their assertions are `[error 15]` notices, the head, and the absence of "Nothing was
   saved", none of which the change alters (the new notice is "[error NULL]"). If either differs, it is listed here as
   observed.
4. Two files already fail identically on both trees (test-omic-norm-module.R, test-prot-norm-core.R); their counts stay equal.
5. R CMD check: 0 errors, 3 warnings, 3 notes on both trees, identical findings.
6. Module CI on the final push (browser and e2e lanes): no prediction beyond "no lane reports a new failure"; any failure is
   compared with the base's last Module CI run.

## Addendum (VAL-497, committed before the final runs)

7. T10 (Summary guard, Save, report and export, both omics, after a failed Manual run): on head the four refusals are present
   after the two failed runs and absent after Skip RUV (first), the successful Manual k = 1 run and the last Skip RUV run;
   on the base tree the refusals are never present (the guard does not exist), so T10's "refused" assertions fail by value
   there and its "allowed" assertions pass.
8. Dependents (39 files) and the new file are re-run on the final tree because the R code changed again (the Summary guard,
   the marker). Prediction for the dependents unchanged: no difference by test. The Summary tests (test-kit207, 212, 243,
   test-omic-summary-module.R) never set `ruv_run_failed`, so the new guard line does not fire there.
9. R tree, instrument fixes: this pass used instrument fix 2 (the test rewrite) and fix 3 (an error that stopped later
   assertions; the DA's current_state_name set by the harness); none remains.

## Addendum 2 (audit Re-check 1; committed before the runs)

10. Observed, not predicted (R1-02): `test-prot-norm-core.R` passes 1499 on head against 1483 on base with the same 379 failures.
    Cause: `omicNormReactiveState()` gains the field `ruv_run_stopped`, and proteomics' tab runs on the shared frame, so
    `protNormW3ExpectSame` compares one more field per case (8 + 4 + 4 = 16 more passes). It is deterministic, harmless, moves no
    stored reference. Prediction for the final head: 1499 passed, 379 failed, the same failures by name and kind.
11. R1-03 repair: the cores call `on_delivered` where the RUV result is delivered, and `ruv_delivered` is set right after the RUV
    step returns. T11 (both omics): a failed Manual run (Summary refused), then a Manual k = 1 run whose RUV is delivered and
    whose RUV figure fails: the head is `_ruv_corrected`, flags TRUE, the marker FALSE, the Summary's guard, Save, report and
    export allow. On the base tree T11 fails by value at the first refusal (no marker exists there); on the head of f3a3de42
    (before this repair) it would fail at "marker FALSE".
12. New-file run on head: all rows pass (T1-T11). On the base tree: the failures of the earlier base run plus T11. The
    dependents are not re-run: the changes since f3a3de42 are two optional arguments of the cores and one callback of the tab
    that is called only at RUV delivery.
