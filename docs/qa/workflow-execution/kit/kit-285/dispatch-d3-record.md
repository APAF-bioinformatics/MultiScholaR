# KIT-285 stage-full send after the repair: record of distributable run 46623571938 (`cf04692e`, both platforms)

Pins fast_duckdb `b757f100`, fast_limpa_dpc `1e0c919a`. Jobs: Windows 10:08 to 12:54 (166 job-minutes), ubuntu-22.04 58, ubuntu-24.04 48: 272 job-minutes = 18.1 core-hours (expected 19.4, ceiling 26.4; line F: 42.9 + 18.1 = 61.0 of 75). Conclusion: failure, the lanes step only, on all three jobs (the stored laptop oracles differ, staging's own drift: 4(b)); every other step passed, including the Windows e2e step and both KIT-052 figure-path steps.

## The repair's tests (Linux, run-tests)
Failing first: `test-workflow-figure-paths.R` at the test commit `6477910f`, run 46610134511: 184 passed, 1 failed, at the new test (`the correlation filter's publication draws in a short folder`), as predicted (the figure's file read back as `NA`).
Base against head with the dependents (run 46612313676, 11 files): figure-paths 184/1 to 185/0 (fixed); `test-kit247-design-resave.R` timeout on both (pre-existing); `test-kit266-limpa-combined-qc-figure.R` timed out on head and ran on base: rerun alone on both (run 46625138936): 210 passed on both. The other files unchanged. Callers of the publication function re-grepped: `publishDIAActionOutputs` (DA, protein QC, normalisation, RUV covariates, correlation, a test fixture, the worker publications) and `publishWorkflowActionOutputs` (worker results, integration results): the correlation filter was the only in-process drawing call site without `withWorkflowShortStaging` (the worker publications copy folders and draw nothing; the test fixture draws nothing).

## Predictions against outcomes
| Prediction | Outcome |
|---|---|
| Windows enrichment lane at 98, session 2's correlation journal complete | **98 passed, 0 errors, 632 s** (was 57 and 1 error at 1,295 s); the second session's wait completed. |
| The DIA lanes complete | Windows GUI-entry `prot_dia` and `prot_dia_limpa` complete every step; e2e Windows 42, 86, 98 and Linux 42, 86, 98 (ubuntu-22.04) as before; the other e2e lanes pass on both. |
| `ruv_covariates` classified A to D | **A**: `compare-diag.py` over 1,078 nodes per job: 40 nodes within the rule, 6 digest-only, none outside; **the largest relative difference is 6.58e-10** (the RUV factors W1 and W2 of the design matrix; the quant table's columns 3.5e-11 at most), against the rule's 1e-6. No sign flip (B), no text or count difference (C), no double outside (D). The digest difference of the state across platforms is a sub-tolerance numeric difference (BLAS/LAPACK) that crosses the 10-significant-digit rounding. (`compare-diag.ruv_covariates.d3.txt`) |
| Rollup `writeBin` sha256 equal on both platforms (D-1) | **Equal on Windows, ubuntu-22.04 and ubuntu-24.04**, both lanes and both columns: `Peptide.RawQuantity` n=6,833 `df0b9468...` and `Peptide.Normalised` n=6,833 `b2b83cfa...` (`prot_dia`); n=6,851 `acad618a...` and `1cb2fc66...` (`prot_dia_limpa`). Bit-identical rollups on identical inputs: contract item 1 is met on the DIA lanes. |
| Session-summary leaves equal, the "+2" gone | The session-summary output leaves no longer differ (the Windows mask forms); the Windows lane-versus-oracle difference lists equal ubuntu-22.04's group for group (132 groups each, trx_screen excluded because the Windows table prints it once and Linux nine times; 0 differences, no `session_summary` key in either). |
| A second product failure stops the run | None: the lanes step fails on the stored laptop oracles only. |

## Comparison of the lane-record leaves (`compare-platforms.py`, `compare-platforms.d3.windows-vs-ubuntu22.txt`)
12,244 leaves per job. ubuntu-22.04 against ubuntu-24.04: all equal. **Windows against ubuntu-22.04: 12,235 exactly equal, 9 differing, all of them the `ruv_covariates` state's digest** in `prot_dia_limpa` (steps `ruv_covariates`, `da`, `da_load`, `session_export`, `summary_*`), classified A above; none outside a tolerance (the records carry digests and text).
A6 (the comparison table), A5 (Windows lanes) and A3's D-1 are met for the DIA lanes; the e2e DIA lanes are compared by pass counts only (the stated limit).
