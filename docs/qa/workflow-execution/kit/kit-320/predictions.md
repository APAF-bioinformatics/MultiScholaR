# KIT-320 predictions (written before any run)

Head `b5a4a5182` on branch kit-320 (code, the three edited expectations, NEWS), `539a9d2b6` = base: v0.9-staging `cc090a899` plus the new
test file only, no code change. KIT-318 has not landed on the branch point (no kit318 tests exist), so the marker row rebase and KIT-318's
two dependents are not in this list. Env `MULTISCHOLAR_TRX_MANIFEST_NOTE=1` on both sides. Counts of expectations are approximate; the
classes (value failure, error, pass) are the prediction.

## Run 1 (5.1 alone): `test-kit320-batch-exact-se.R`, base against head, with R CMD check on both

New file, 9 test blocks (T1, T2, T3 lipid, T3 metab, T4 lipidomics, T4 metabolomics, T5, G1, G2).
- Head: all 9 blocks pass, 0 failed, 0 errors, 0 skipped. Any skip is an instrument gap (a package missing), not a result.
- Base, by value (no new helper is called before the comparison): T1 1 failed (exact standard deviation); T2 2 failed (exact standard
  deviation; G1 (b) "differs"); T3 lipid and metab 3 failed each (pos and neg exact, mixed neg exact); T4 each 1 failed (the field is
  absent on a current-rule run), its earlier-rule half and the replay half pass (guard); G2 3 failed (label, exact sentence, old sentence
  absent for the exact state), the old-sentence and legacy checks pass.
- Base, errors: T5 stops with 1 error at `ruvBatchSeInForce` (absent on base) after about 8 failed value expectations (4 new method codes,
  3 table rows, the marker row). G1 passes on base and head (guards).
- Verdict `only-on-head` for the new file (base lacks it as a test of head code: the file is present on both, so the compare shows
  base failures against head passes, verdict `fixed`).
- R CMD check: no new finding against base (the code diff adds one marker row, two helpers, one report-source row, no new export or Rd).

## Run 2 (5.2, sent only after Run 1 is read): the changed files and every dependent, base against head, with R CMD check on both

Dependents (grep-derived, existing on the branch point): test-kit314-batch-{classic,limpa,omics,options,declaration,audit,trx}, test-prot-ruv-factors-in-model,
test-dia-limpa-ruv-rules, test-kit127-omics-ruv-factors, test-kit129-run-path, test-omic-norm-ruv-design, test-workflow-saved-da,
test-kit128-tech-reps-lipid-metab, test-kit201-treat-moderation, test-workflow-omics-da-contrasts, test-kit309-lipid-metab-app-route,
test-workflow-analysis-record, test-workflow-operation-registry, test-workflow-lipid-declarations, test-workflow-metab-declarations,
test-workflow-dia-products, test-workflow-prot-declarations, test-omic-norm-module, test-omic-da-module, test-omics-summary-core,
test-omic-summary-module, test-module-ci-prot-da, test-module-ci-trx-da, test-trx-norm-module, the two frozen snapshots
(test-workflow-omics-binding-steps, test-workflow-omics-declarations), test-kit236-report-sentences, test-kit227-report-ruv-sentences,
test-prot-summary-report-templates, test-kit280-prot-threshold-values, test-prot-missing-value-counts, test-kit242-normalisation-fallback,
test-kit224-ruv-feature-levels, test-ruv-control-anova-grouping, test-kit312-{audit-repairs,correction-pass,gui-control-list,
qc-modules-control-list,supplied-controls-qc-exempt,trx-controls-removed}, test-kit313-{first-pass-cap-and-check,replay-091-records},
test-kit315-lipid-metab-ruv-panel (49 files).
- Expected `same` on base and head (counts equal) for every file except:
  - `test-workflow-omics-binding-steps.R` and `test-workflow-omics-declarations.R`: frozen snapshots already failing on both sides
    (VAL-181, VAL-189, VAL-320); verdict `message-changed` (the fixed row on lipid_ruv and metab_ruv).
  - the three edited files (test-kit314-batch-classic, test-kit314-batch-limpa, test-workflow-prot-declarations): base runs the unedited
    expectations, head the edited ones; both pass; verdict `same`.
- Files that already fail on base keep their base failures (message identical). No `new-failure`.
- R CMD check: 0 errors, no finding only on head.

## Ceiling

First pass 38 core-h (priced 34.4 from the recorded per-file seconds, A1-08), one correction pass 10 (48 total). Core-h = job minutes x 4 / 60.
Stop at the ceiling. One send each; a resend only for a mechanics failure with no result, under a new request name, recorded.

## Outcome of Run 1 (added after reading)
Held except one instrument defect: base 44 passed, 24 failed, 2 errors (predicted failures on T1-T5, G2 by value; T5 error); head 76 passed, 0 failed,
1 error in G2 (`omicGuiRuvRecordTexts()` returns an atomic vector, so `$se_contrasts_fit` is invalid: a test-code defect, fixed to `[["se_contrasts_fit"]]`).
The G2 expectations after the error did not run on head. R CMD check: 0 errors, 3 warnings, 3 notes on both, no finding only on head. 3.46 core-h.
Correction (instrument fix, new request name kit320-g2fix): new file head only, prediction 0 failed, 0 errors on head.

## Outcome of Run 2 (added after reading)
Held except two surprises, both explained: (1) the frozen digests of test-workflow-saved-da (limpa provenance) and test-omic-norm-module (lipid/metab provenance), failing on both sides, differ in value on head (message-changed; predicted `same`): the new fixed row enters the step provenance digests. No new failure. (2) kit314 classic and limpa show count-changed (+3 each) from the edited expectations. G2 errored again in the new file (the template's glue reads `params`): test defect, `params`, `d66_log` and `tibble` added as test-kit236 does. 27.58 core-h; cumulative 31.04.
Resend `kit320-g2fix`: new file head only, prediction 0 failed, 0 errors.

## Outcome of Run 3 (kit320-g2fix-8eaffc15)
Held: new file on head 83 passed, 0 failed, 0 errors, 0 skipped. 0.75 core-h. Total 31.79 core-h of the 38 first-pass ceiling plus 10 correction; no valid result was re-run.

## Stored references that moved (VAL-410 re-record; not updated here)
- test-workflow-omics-binding-steps (KIT-094 snapshot): lipid and metab step 9 parameters 15 -> 16 (the fixed row ruv_batch_se); already failing on both sides.
- test-workflow-omics-declarations (KIT-073 snapshot): predicted to move by the same cause; NOT OBSERVED (`same` on both sides, failure message identical).
- test-workflow-saved-da (KIT-112 W1 (a), W2): the limpa_one_contrast provenance digest (frozen b277eb81...) takes a new head value 6e837d3f... (base 07dd1e74...); failing on both sides.
- test-omic-norm-module: lipid and metab manual and automatic provenance digests (states and outputs identical) differ head from base; failing on both sides.
- study_parameters.txt lists ruv_batch_se for current-rule batch states; limpa report sentence for batch and factor states.
No stored reference file was edited.

## Record corrections (implementation audit I-07)
- Run 2 did not repeat R CMD check (the code was unchanged since Run 1); this was a deviation from the predicted "plus R CMD check" and is recorded here.
- G2's base half (fail-first by value) was never observed: base G2 errored on the instrument defect in Run 1 and Run 3 was head only. The merged-tree run observes it.
- Predicted verdicts missed in Run 2: `test-workflow-saved-da` and `test-omic-norm-module` (message-changed, provenance digests only, predicted `same`), the kit314 count changes (predicted `same`).

## Run 4: the merged tree against current staging (written before the send)
Head: kit-320 `75643b9bd` (KIT-320 merged with staging 701efb150; the repairs of the implementation audit). Base: `7e7ff0ceb` = staging 701efb150 plus
`tests/testthat/test-kit320-batch-exact-se.R` only, no code change (branch kit-320-base). `MULTISCHOLAR_TRX_MANIFEST_NOTE=1` on both sides, R CMD check
(with build and install) on both sides, extra package sva. 52 files (the audit's list). Hard ceiling 34 core-h for this run, re-sends included.
Projection from recorded times: Run 2's 50 files, both sides, 413.7 job-min; R CMD check both sides 28.5; KIT-318's two files 9.3 to 14.0; the new file grows from
49 s to an estimated 5 to 10 min per side (four omics journeys with a DA, two replays of each, one classic journey): +10 to +18. Total 462 to 474 job-min =
30.8 to 31.6 core-h point estimate (34 with 10 percent margin at the top).

New file (12 blocks: T1, T2, T3 lipid, T3 metab, I-01 lipidomics, I-01 metabolomics, T4 lipidomics, T4 metabolomics, T4 classic, T5, G1, G2):
- Head: all 12 pass, 0 failed, 0 errors, 0 skipped. Mechanics risks that would be instrument defects, not results: real `dpcQuant` on the hand-built precursor matrix (T2),
  the classic batch_in_model parameters (T4 classic), `process$model` shape (guarded), the report template's functions (G2).
- Base, by value: T1, T2, T3 (both omics), I-01 (both: method code and field, then the P.Value change), T4 (both omics: the current-rule field; classic: the recorded
  row and the exact code), G2 (label, exact sentence, covariate sentence, report source) fail; T5 errors at `ruvBatchSeInForce` after its value failures; G1 and the
  earlier-rule halves (replay, kernel equality at the earlier rule) pass.
- Verdict for the file: `fixed`.
Other files:
- `test-kit314-batch-classic.R`, `test-kit314-batch-limpa.R`: count-changed (+3 each, plus the names() assertions), both pass.
- `test-workflow-saved-da.R`, `test-omic-norm-module.R`, `test-workflow-omics-binding-steps.R`: `message-changed`, provenance digests only (binding-steps: step 9 gains one fixed
  row); failing on both sides as before.
- `test-workflow-omics-declarations.R`: `same` (failing on both sides, move not observed).
- `test-kit318-trx-legacy-estimation.R`, `test-workflow-trx-declarations.R`: `same`.
- Everything else (45 files): `same`. R CMD check: no finding only on head.

## Run 5: the new test file only, after the test repairs of the Run 4 diagnosis (written before the send)
Basis: tickets/kit/audits/DIAG-KIT-320-run-47577262372.md. Test-only change (commit 6a900092f), no R/ code. Head: kit-320 at 6a900092f. Base: staging 701efb150 plus
the repaired test file only (branch kit-320-base). New file only, base and head, no R CMD check, `MULTISCHOLAR_TRX_MANIFEST_NOTE=1`. Projection 1.6 core-h
(Run 1's test jobs 23.4 job-min); ceiling: the 3.01 core-h left of Run 4's 34.
Rulings: G-A and G-C are instrument defects with no result, re-sent under VAL-54. G-B (the config `list()` at the RUV commit; the fixture's design state carries
`list(qc = list(mode = "declarations"))`) is a test-construction defect that appears on base too; ruling in the VAL-55 form: not a valid observation of shipped
behaviour, the fix rides in this re-send. Added by the coordinator: the DA result tables of an earlier-rule record, replayed, must equal the original's
(KIT-201 pattern; the state-only `mismatches` check does not cover them); its first observation is a result and is judged as it comes out. Nothing else changed:
no expected value, threshold or other comparison.
Head: 0 failed, 0 errors in all 12 blocks, including:
- I-01 lipidomics and metabolomics: pass (the process route equals the kernel under both rules; the earlier rule writes no field; incomplete features change P.Value).
- T4 lipidomics and metabolomics: replay mismatches `character()` for the earlier-rule and the current-rule record; DA tables of the replayed earlier-rule record
  `identical` to the original's. Uncertainty: the first observation of the DA-table comparison.
- T4 classic: pass; first time this path runs the classic `batch_in_model` declaration through `runSavedOperation` and the replay. The block has no DA, so no DA
  comparison is added there (the states, fingerprinted by the replay, are its comparison).
Base: the fixed I-01 blocks fail by value (method code and field, then the P.Value change); T4 omics and classic fail on the current-rule field/row and the exact code
(the earlier-rule halves may pass, DA tables likely identical there); T1, T2, T3, T5, G2 fail as in Run 4; G1 passes.
Verdict for the file: `fixed`.
