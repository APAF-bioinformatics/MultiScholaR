# KIT-285 diagnostic send (line F's second run): predictions and rules, written before the dispatch

`gh workflow run distributable.yml --ref kit-285 -f stage=full -f platform=both` (pins fast_duckdb `b757f100`, fast_limpa_dpc `1e0c919a`; parse gate clean). Test tooling only: no product code changes, no comparison rule widened. Cost: expected about 19 core-hours (run 46563474111: 19.4), ceiling 26.4.
S-4's one cause analysis of (d)'s findings: 13 differing digests, the Windows enrichment lane's wait, and the open D-1 (rollup bit identity), read from the new lines by `packaging/verify/compare-diag.py` and `compare-platforms.py`.

## What is printed (all `FPRINT` lines, printed by the existing steps; the Windows and both Linux jobs)
- `prot_dia_limpa`, state `ruv_covariates` at the steps `ruv_covariates` and `da`: `DIAG` lines (every node of the object: doubles at `%.17g` with NA kinds spelled out, in order, chunked under 1,300 characters; nodes of more than 5,000 values by length, NA count, min, max, sum; text exactly or by sha256; the rounded digest of every node).
- Both DIA lanes: `TEXT` lines, the session summary output's masked text uncapped in chunks of 1,200 characters (a masking check).
- Both DIA lanes, after `qc_peptide_rollup`: `ROLLUP` lines, the length and the sha256 of `writeBin` of `Peptide.RawQuantity` and `Peptide.Normalised` in stored order (contract item 1's own form).
- The Windows and Linux e2e lane `proteomics-enrichment`: the normalisation waits are 900 s (it was 240 s) in both sessions, with a status poll every 30 s and the CPU seconds of the R, chrome and node processes at the start of each wait and, after 240 s, twice 60 s apart: the `observation` column of the e2e summary.

## Outcomes declared for the ruv_covariates state (`compare-diag.py`, Windows against ubuntu-22.04)
- **A** every double within the rule (1e-6 relative or 1e-9 absolute), every other node equal: the digest difference is a sub-tolerance numeric difference crossing the 10-digit rounding. Record "agrees" with the largest relative difference.
- **B** doubles outside the rule only for whole columns that equal the other platform's after multiplying by -1, everything else within the rule: an RUV factor's sign, an equivalent parameterisation (the DA leaves equal). Record "agrees except: factor sign". Tell the owner (the Methods' wording of RUV factors).
- **C** a text or count node differs. A path, a time or a masking artefact is a recorder effect (fix the mask, not a result). A discrete scientific field (k, control count or ids, rule, applied flag) is S-4: cause analysis, then a product repair.
- **D** a double outside the rule that no column sign explains: S-4.
My prediction: A or B (RUV factors from an SVD are identified up to sign); a sign flip is the more likely reason for a difference that crosses 10-digit rounding at the factors only.

## Other predictions and rules
- **Rollup (D-1):** the `ROLLUP` lines (length and sha256) are equal on Windows, ubuntu-22.04 and ubuntu-24.04 for both lanes and both columns (the DIA lanes read the same input files). Any difference is a bit difference in the rollup: S-4, a defect.
- **Session summary:** the `TEXT` lines differ in a path or time segment only (Windows paths are 69 and 75 characters longer in the two lanes: 341 against 272 and 371 against 296): a recorder masking effect. Any other difference is a result.
- **The "+2" Windows discrete differences per lane** are the session-summary output of every lane (read from run 46563474111's log: `outputs ... session_summary`, 2 per lane, present in all nine Windows lanes and absent on Linux): the same effect as the session-summary digests; they go away when the text is the same after masking.
- **Enrichment wait, declared rule.** Slow (an instrument matter): the normalisation completes within 900 s in both sessions and CPU seconds of the app's R process rise between the two samples; then this lane's Windows wait is set to at least twice the largest observed time, and the Windows normalisation time is a result for users (no threshold); A5 is met when the lane then passes 98.
  Hang (a product defect, S-4/S-6): still `pending` at 900 s, or no CPU progress between the samples, or the worker absent. Session-order effect: the first session's app still alive and busy at the second's start (a process list at the start of the second wait shows it): a harness or shutdown defect classified by who owns the process.
  My prediction: slow, and the second session slower than the first because the first session's processes are alive.
- Linux: the same lane-versus-oracle differences as in run 46563474111 (identical on both Linux jobs), enrichment 98; the Windows lanes as before; nothing else changes.
