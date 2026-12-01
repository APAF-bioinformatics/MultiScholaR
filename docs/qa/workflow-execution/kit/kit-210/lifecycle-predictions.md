# KIT-210 L1: predictions written before the send (2026-12-01; bound commit ad88a713cb04bef48e0420545be1073eec48d042)

Written before any L1 request is copied to `requests/`. A verdict not listed here, or against its prediction, stops L1
(the coordinator's rule); a mechanics defect is fixed under VAL-54 only after this file is amended first.

| Request | Predicted outcome |
|---|---|
| k210-l1-1 (proteomics part A with the E7 fault; D5 cells; run-aligned masks) | every script exits 0; every unit completed or a classed refusal; E7 (route refusal, guard refusal, forced crash) recorded with classes and the job continues; E1', E2' (C3, C4a, C7), E3' (C6), E4' , E4'' (C4b, C3 = C4b), E6, E8, G1 pass; G2: every candidate completes |
| k210-l1-2 (lipid/metab part A; sensitivity; part B) | as l1-1; E2', E3', E4''_none pass exactly on lipid/metab (levels restored for every arm); part B statuses are ok, none (k = 0) or classed refusals (KIT-190, KIT-242 notices), reported only |
| k210-l1-3 (E1 proteomics; E1''; E10) | E1 passes on every proteomics cell (50 columns identical); E1'' passes; E10 is predicted to report differences on the proteomics filter counts (KIT-280 rule B) and on B, C*, A1 and the DA columns; this is a finding, not a failure of the instrument |
| k210-l1-4 (E1 lipid/metab and the sensitivity panel) | E1 passes (candidates off keep KIT-185's post-processing exactly) |
| k210-l1-5 (E1 part B) | E1 passes on part B (legacy and declared comparators as KIT-185) |
| k210-l1-6 (E1 D5 cells and run-aligned masks) | E1 passes |
| k210-l1-7 (scorer scale test) | completes; rows, seconds and peak memory recorded |
| E10 on lipid/metab (in l1-3) | filter counts differ from KIT-185's where a feature has fewer than two values in every group (KIT-217) at high missingness; the DA columns differ (levels, KIT-224); B, C*, A1 may differ in the last printed digits |
| Timing | every script finishes inside its timeout, that is under 1.5 times its plan; a script over 1.53 times its plan is reported as a G3 matter |

Every outcome not listed (a failed E1, E1', E1'', E2', E3', E4', E4'', E6, E7, E8 or G1, a candidate that does not complete,
a timeout) is unpredicted: stop and hand back. Known stale comment: `sim-k210.R:1237` still says "up to a constant per
feature (R3)"; the code compares exactly (left alone, so the bound script hash does not move).

## Amendment 1 (2026-12-01, after the first L1 send; the coordinator's rulings on DIAG-KIT-210-l1-20261201)

Written before any fix is committed. VAL-54 send 1 of 3 for each item below; no request is re-sent until the owner's answer on C4a is relayed.

- **E4' (reading, option (2)).** E4' forms C4b's W without C4b's guard (the guard is an admission rule, not part of W) and passes, one row per arm, when the two W are `identical()` or when both refuse because k is not below the complete controls (C4b's `candidate_w_refused`; the declared route's classed refusal, `ruv_k_above_limit`). A guard shortfall alone is no longer a failure. Predicted on re-send: E4' TRUE on every arm of M1, M1b and L1b, including the arms where the complete count was below the guard (M1 vd10 reps 401 and 403, M1b vd10 reps 401 to 403, where the declared route refuses at rep 403).
- **Scorer (l1-7).** Predicted: the scale test completes on the counted mix (part A plus sensitivity, run-aligned, part B and the determinism rows at counted size); the peak memory is measured and reported, and if it exceeds about 14 GiB it is reported, with no change of runner without the coordinator's word.
- **C4a's empty output (G2).** The `daTable` empty-input guard returns an empty table (tested 0, power 0, FDP 0, lost stays 1) without calling the package; the owner decides whether C4a is dropped or kept with the empty-table reading. Predicted if kept: G2 TRUE with "DA calls that stopped 0" for M1 401, 403 and M1b 401.
- **Reuse.** The E1 path (l1-3 to l1-6) and E10 are predicted untouched by these repairs; the units to re-send are listed with the repairs in KIT-210 24.10.

## Amendment 2 (2026-12-01, RC2-01 of the re-check of the L1 repairs; written before the re-send)

The l1-7 memory outcomes. The first scale run peaked at 14.82 GiB on 8.66 million part-A rows on a 4-core, 16 GB runner; the counted mix adds about 27 % more rows and the alias removes one copy of part A, so whether it fits cannot be told from here. Three outcomes are predicted as valid:

1. **Completes** (check-scale.tsv `result` = completed), with the peak reported; if the peak exceeds about 14 GiB it is reported, and the runner is not changed without the coordinator's word.
2. **"cannot allocate"** written to check-scale.tsv (`result` = error: cannot allocate ...): R's own allocation failed and was caught. A valid unfavourable measurement of the counted footprint, not an instrument defect.
3. **A kernel out-of-memory kill:** exit 137 in scripts.tsv for the scale script and no check-scale.tsv. The same reading: a valid unfavourable measurement, not an instrument defect.

What follows from outcome 2 or 3 (the coordinator's ruling): the counted scoring runs on a larger runner; l1-7 is not repeated on the same runner and is not a VAL-54 item. The larger runner is priced in core-hours as cores x hours: the scorer is single-threaded R and the scale script took about 3,150 s (generate 1,130 s, score 2,019 s), so about 0.9 h per scoring pass, which is about 7 core-hours on an 8-core runner (32 GB) and about 14 on a 16-core runner (64 GB) per pass, against about 3.5 on the 4-core runner; the counted scoring has two jobs (section 11, SC), so about 14 to 28 core-hours for an 8-core runner (indicative). The larger runner needs the coordinator's go before any request uses it, and its cost is added to the running ceiling then.

Any other l1-7 result (an error that is neither of these) is unpredicted: stop and hand back.

## Amendment 3 (2026-12-01, VAL-454: C4a is kept; the 'unusable' rule; written before the scorer and declaration change)

- **The rule (VAL-454).** C4a is kept in the measurement. A unit in which C4a loses every feature (features lost = 1 in every scored replicate of the unit, the guard leaving no target corrected) is classed `unusable` for C4a, never `better` or `trade-off`: such a unit adds no evidence to rule 2 (c) (materially better). The decision tables show features lost beside C4a's FDP and power; a table `unusable.tsv` lists each such unit with its mean lost, FDP and power, and the share of replicates in which the table was empty. A unit where C4a is empty in only some replicates is not classed unusable (it is shown through `share_empty`), and (VAL-455, the owner 2026-12-01) it gives no false discovery proportion evidence that C4a is 'materially better' (rule 2 (c)); its other estimands (B, C*, A1, power, features lost) still count. X8 also asserts that the FDP row of a partly empty unit is dropped and a B row of the same unit is kept.
- **Predictions.** A constructed case (X8: C4a with lost 1, FDP 0 and power 0 against an elevated S) classifies as unusable and contributes nothing to `better`: pass. It runs inside l1-7 (`--scale`), written to `check-x8.tsv`. The re-send set stays l1-1, l1-2, l1-7; E1 and E10 are untouched (the change is in `score-k210.R`'s `scoreAll` and the scale mode, plus the declaration).

## Amendment 4 (2026-12-01, RC3-03 and RC3-01; written before the change)

- **RC3-03.** In l1-7 the X8 self-test is written to `check-x8.tsv` first, inside a `tryCatch` and before `scoreAll`, so that a memory kill or an error of the scale scoring cannot lose it. Predicted: `check-x8.tsv` is present with `pass` TRUE in every outcome of l1-7 (including the "cannot allocate" and exit 137 outcomes of amendment 2); a FALSE or an error row there is unpredicted.
- **RC3-01.** At send time l1-7's `out_pattern` is `^check-(scale|x8)\.tsv$`, set with its `package_commit` and `label`.
- RC3-02 (a partly empty unit giving FDP evidence) is held for the owner; nothing is written for it. Superseded by VAL-455, see Amendment 3 (0d169842).

## Amendment 5 (2026-12-01, after "L1 read" L1R-01 to L1R-03; written before the repairs)

- **Correction of the records.** The first send and the re-send of l1-2 were recorded as part B "clean" and "as predicted". The status files show 126 crashed part-B lipid candidate arms in both sends (L2 on both routes, L1b legacy), error `lipid_id_column ('feature_id') not found`. They were not as predicted; the part-B G2 was not written, so the checks file hid them.
- **L1R-01 (VAL-54, first correction of this item).** `candidateB` builds each assay's sub-object with only that assay's levels (`sim$assay[ids]`). Predicted on the re-send of l1-2: part B has 0 crashed arms in `status-l1-2-partb.tsv`.
- **L1R-02.** Part B writes one G2 row per lifecycle unit (candidate arms crashed 0). Predicted: every part-B G2 row TRUE.
- **L1R-03 (a).** In `daTable`, with the candidates on and an assay absent from the input, the object is built with the assays present, so the absent assay's features are "not called" (6.3) instead of NA from a stopped call. A constructed check `X_assay` asserts it. Predicted: `X_assay` TRUE in l1-2; `da_errors` stays 0.
- **Reuse.** The changes touch only `candidateB`, the part-B unit and `daTable`'s candidates-on path; l1-1 and l1-7 at e918ee90 are carried over by the diff argument (no script they run changed in a path they reach), subject to the auditor.

## Amendment 6 (2026-12-01, "L1 read 2" L1R2-C: the scorer's memory; written before the change)

The counted scoring must fit the 16 GB runner with margin. The change (option (a)): `scoreAll` reads parts A, B, S and R with the 26 columns it uses, E5's determinism rows and E5's reference rows in full (the reference read separately, before part A); `readRowsIn(dir, pattern, columns = NULL)` keeps its default, so `--k185` and the other callers are untouched. A proof request on the standard runner runs `--scale` twice (full reading with `K210_SCORE_COLUMNS=all`, then the default) and `--compare-scale`, which md5-hashes every file under both `scored/` directories. Three outcomes are predicted as valid:

1. **Identity passes and the reduced peak is at most 11 GiB** (on the synthetic counted mix of 10.88 million rows): the counted scoring runs on the standard runner with the reduced reading.
2. **Identity passes and the reduced peak is above 11 GiB:** step 4 follows (read parts B, S and R lazily, just before first use, `rm()` after part B), then a repeat of the proof; if the peak is still above 11 GiB, the larger runner is the remaining route, with the coordinator's word.
3. **Identity fails** (a file differs or the file sets differ): an instrument defect, mechanics only (VAL-54), to be diagnosed from the two `scored/` directories; no counted scoring runs on the reduced reading until identity passes.

Also predicted: X8 TRUE in both scale runs; both runs complete; the full run's peak is near the first measurement (about 14.7 GiB). Any other result is unpredicted: stop and hand back. Cost about 6 core-hours expected, about 9 at the ceiling.

## Amendment 7 (2026-12-01, the proof run 46538852082; written before the repair and the second send)

The first proof run (script timeouts of 65 minutes) completed the full reading (peak 14.72 GiB, generate 1,331 s, score 2,212 s) and timed out the reduced reading (exit 124 at 3,900 s, no peak, 9 of 19 scored files written, all byte-identical to the full run's). That is a **fourth outcome of Amendment 6: a timeout of the proof, an instrument defect** (no result judged; VAL-54 send 2 of at most 3 for this item). Cause: the E5 reference was read from every part-A file at full width and filtered afterwards, so the reduced path parsed part A about twice; the proof's timeout was also too tight against runner-speed variation. Repair: the E5 reference is read only from the `a-<cell>-*` files of the E5 cells (P0 and M2), each filtered as it is read; the proof's script timeouts are 120 minutes (ceiling 18 core-hours). The pass condition is unchanged: all 19 files byte-identical, X8 TRUE in both runs, and a reduced peak at most 11 GiB. A second timeout of the same kind would stop and be reported (the counted scoring's timeout would then be reconsidered).
