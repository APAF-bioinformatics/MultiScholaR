# KIT-317 declared amendment 2 (Cox supplied cell and secondary reading)

This file is the amendment text, committed beside `declaration-092.md` (section 15 is not written into the frozen file). **The run commit is the commit that adds this file**; its hash is recorded in the ledger row and in the request, not here, and so are the harness-test run id, the request label and the sha256 of this file at the run commit. KIT-322 is merged: `b0a8e8e97a5a6afa0294ce429cee1852addbb981` = b0a8e8e97a5a6afa0294ce429cee1852addbb981 (VAL-701, G1 passed in AUDIT-KIT-322-impl-20261207).

## 1. What is amended, and why

| | |
|---|---|
| Authority | VAL-697 (owner, 2026-12-07); KIT-322 section 10 (r0.3, sha256 `866557ed...`); VAL-698 (Q1, Q2) and VAL-699 (M1: left-out rows include rows an entry matched as-is; M7, M8, H3, H4). |
| Findings | Results audit R-01 (Cox `supplied_controls` ran with 1,019 of 2,847 listed controls; 1,384 truth nulls tested) and R-02 (the secondary Cox reading, VAL-560 G and VAL-589, read "not computed: species not supplied"). |
| Class | R-01: product defect, repaired by KIT-322; the harness check that did not catch it is amended. R-02: instrument defect, no result (`counted.R:402` called the two-argument loader with one argument inside a swallowing `tryCatch`). |
| Item re-sent | Request `k317-r2cox-amend`: script 1 of `k317-r2-lfq-tmt` (unit `cox-full`, all six options) and the set score, a Cox-only request. All six options re-run because the three `frame_offset` rows are written by the scorer of the same job and the differential tables never leave the job. |
| VAL-54 and VAL-537 | Attempt 1 of 3 for the Cox script; R-01 and R-02 are one failure group with one correction pass. **VAL-537 in force at this send, not relied on.** If any of closure conditions C1 to C4 (section 5) is not met, stop and report; no second correction without a new decision. |
| Not amended | Every other request and script (IonStar script 2, TMT script 3 and all others), every prediction of the frozen r0.5 table except as stated in section 5, thresholds, measures, declared comparisons, options, units, seeds, the 60-minute per-cell limit, the chunk limit, the 160 core-h ceiling and its cancel rule. |

## 2. The harness change (branch `kit-317-cox-amend`, from the pinned harness code head `7f56afa1a`)

Two local commits: `ddb0bf1b7` (first pass) and **`dbedf565f`** (correction pass; the tip). The diff `7f56afa1a..kit-317-cox-amend` applies cleanly to the freeze tree (`d666b660f`) and to `380ec6497` (`git apply --check`). Four files change; the rest of the pin table is byte-equal.

| File (under `docs/qa/workflow-execution/kit/`) | Old blob / sha256 prefix | New blob (at `dbedf565f`) | New sha256 |
|---|---|---|---|
| `kit-295/counted.R` | `5fb6b4721667` / `f8dd652b48aa` | `6c397bd09836` | `a64209bb898091346563cad5754418b3f4edbe2dca5b00647166adf097c91a8c` |
| `kit-295/k295-cell.R` | `0310781a0696` / `314e5d533c05` | `4e22ded8c518` | `dde6258615032763f3aef0263eefc35472c39a6753dc04d2c5b4a6ff1bd91359` |
| `kit-317/harness/k317-harness-lib.R` | `ae11217d2440` / `5376f2a7338b` | `39155e45b942` | `e425bf3f4f274c1275acd4a873ab5010a6add20e9d84acbc0502d0305da83fd1` |
| `kit-317/harness/tests/test-k317-harness.R` | `7a0637e0c347` / `876996b33ec2` | `3bcba99c75ba` | `886aeb348317745408e4ca261c0b0393a056ba4ea9ad7dfbf985a54b1c065dca` |

(The four values above are the new pin values; re-take with `k317-pin.py` to a scratch path at the run commit; any audit edit changes them.) The run commit also moves the pinned `freeze/spend.tsv` and, from `380ec6497`, the declaration file; these are the declared moves.

What it does:

1. **R-02 (A-01).** `counted.R:402` calls `k317LoadSpecies(env$loadKeyState, data_dir, <unit dataset>, declared = <set starts with cox>)`. The species are read from the real key state: `st$species` if present (kit-160), else `st$classes[, c("key","species")]` (kit-161: `list(dataset, classes, index, accessions)`, `prepare.R:523-528`). For the declared reading (Cox) the unit's scorer wiring **stops** when the loader fails, when the state has no key/species table, or when the table has no `"human"` value: `scorer-error.txt`, then the score fails. Other units record `species-error.txt` and continue as before.
2. **R-01 (A-02, A-03).** Check `supplied_found_count_as_expected` and check `supplied_kept_equals_last_protected_kept` (C5) in `checks.tsv`; `controls-app-count.tsv` gains `expected_found`, `not_found_reasons` (named), `left_out_merged`, `left_out_were_controls`, `kept_by_exemption`, `last_protected_kept`. The reasons travel as a named list through `record.json` (an atomic vector lost its names in JSON and disabled the zero rule). Rule: expected found = listed minus the sum of the five reasons; FALSE when found differs, when `in_a_group_only` or `not_in_table` is above 0, when a reason name is outside the five of KIT-322 (or the object is unnamed or in the sanitised `{count, sha256}` form), or when a Cox cell carries no reasons. Every input is length-guarded: a failed or refused Cox cell gives NA or FALSE, never an R error.
3. Field names are those of KIT-322 r0.3: `ruv_control_list_not_found_reasons` (`removed_by_a_step`, `in_a_group_only`, `merged_not_all_listed`, `dropped_by_cleanup`, `not_in_table`), `ruv_control_rows_left_out_merged`, `ruv_control_rows_left_out_were_controls`, `ruv_control_count_kept_by_exemption`, `ruv_control_list_translated`. G1 (re-read at the merge) stays in the checklist.

Tests (in `test-k317-harness.R`, run on a runner at the run commit, G3; none has run yet): `R-01: the found count is held against listed less what the record could not match`; `A-02: an unknown or unnamed reason fails the check ...`; `A-02: the reasons survive record.json (named list, jsonlite round trip) and the counted.R pair path reads them` (in_a_group_only = 3 reads FALSE; unknown name FALSE; C5 last filter decides); `A-03: a failed or refused Cox supplied cell ... never an R error`; `R-02/A-01: the species come from the real kit-161 state shape ...` (a fake loader with the real `list(dataset, classes, index, accessions)` shape; NULL species stops the declared reading; a missing data set stops it); `R-01/R-02: counted.R uses the new checks ...`. Known limit: the species test uses a loader of the real shape, not the real `installKeyState` on a synthetic Cox table (its required columns are not testable here without R).

Limit of the in-job check, as the audit puts it: the arithmetic clause is the app's own sum. What fails an attempt that reads R-01-type loss is the combination C1 to C3 below; no independent expected count from the none cell is needed.

## 3. New declaration for the Cox supplied cell

> **Cox `supplied_controls` (amended; replaces the first-run cell, which is void).** The control list is the 2,847 human proteins of the Cox truth present in the import table, in the import spelling (VAL-588), carried by the app through `protein_accession_cleanup` before matching (KIT-322, VAL-697; Q1 and Q2 of VAL-698; M1 of VAL-699). The cell runs at the run commit. **Replacement of the section 2 run-branch check for this request:** the exclusion diff against `694cc9326` is not empty by design; it lists only paths under `R/`, `DESCRIPTION`, `NAMESPACE`, `inst/`, `man/`, `src/`, and `git diff --quiet b0a8e8e97a5a6afa0294ce429cee1852addbb981 the run commit -- R DESCRIPTION NAMESPACE inst man src` is empty; and `git diff --quiet 694cc9326 b0a8e8e97a5a6afa0294ce429cee1852addbb981^1 -- R DESCRIPTION NAMESPACE inst man src` is empty (KIT-322 is the only package change), or each other change is named and audited. **Secondary reading (VAL-560 G, VAL-589, SC-6):** `frame_offset`, `truth_bias`, `truth_rmse` and `null_error_summary` centred on the tested human proteins (`species:human`) are computed on the three declared rows `none`, `groups_all_features`, `legacy_automatic` and exist on no other Cox row. The primary (uncentred) measures are those of the original run and of 0.9.1.

## 4. Which run stands (down to the score files)

- **The original r2 run `47700096466` stands for everything except** the Cox `supplied_controls` rows (void) and the three `human_centred` rows. That includes all of IonStar and TMT R0 and the other five Cox options' primary rows.
- **Rows taken from the amended run:** every Cox `supplied_controls` row of `metrics.tsv`, `agreement.tsv` (the four Cox pairs that involve `supplied_controls`) and `table-twin.tsv` (the Cox supplied row), plus the three `human_centred` rows of `metrics.tsv`. **Not used from the amended run:** its `exemplar.tsv` (in a Cox-only job the band has `n_sets` 1; the band row stays the original's, with the R-10 edit), its rows for the other five options, `set-unpaired.tsv`, `pairing-check.tsv`.
- **Void rows, dropped by run id after the report filter, counts recorded in the results ledger row (A-13):** in r2 (`47700096466`) every run of unit `cox-full` with option `supplied_controls` in `metrics.tsv`, `agreement.tsv` and `table-twin.tsv`; in the original r4a (`47700101877`) every qbal run (VAL-695). The filter itself only drops replicas; this is a second, explicit step.
- **Overlap identity (as VAL-695, executed scope):** for the five non-supplied Cox cells, blind comparison of outcome, fingerprint and parts, `matrix_pre_ruv`, call counts and table hashes. A mismatch is a finding and never decides which run is used. **If the identity fails for `none`, `groups_all_features` or `legacy_automatic`, the `human_centred` row of that option is reported with the amended run id and the mismatch finding, never as if it paired the original's primary rows.**
- Both runs stay on disk. The R-02 reading cannot be assembled from the original run (differential tables never leave the job).

## 5. Closure conditions and predictions, declared before the send

All of C1 to C4 must hold or the attempt failed. **C5 (M8) is a declared, recorded check, not a failure condition (AUDIT-KIT-322-plan M8 closure evidence; KIT-322 10.3).**

**C1 (in-job checks).** `plan_check_files_clean`, `plan_rows_equal_completed_cells`, `supplied_listed_count_equals_app_listed` and `supplied_found_count_as_expected` TRUE; the reasons present and named; `in_a_group_only` = 0 and `not_in_table` = 0 (every one of the 2,847 entries is an exact import key; `controls-mapping.tsv`: `table_spelling == exact_identifier`, "matched by the preparation"; the import state holds all 6,566 input rows, so step 4 of KIT-322 2.2 cannot be reached); no `scorer-error.txt`; no `species-error.txt`; `input-cache.txt` per S8 (`restore_hit=true`).

**C2 (found floor).** `ruv_control_list_found` is at least **2,700**. Derivation: listed 2,847; minus at most 64 entries in merged rows (6,566 to 6,534 rows is at most 32 rows removed, so at most 64 contributing entries; under VAL-699 M1 this includes entries matched as-is); minus an allowance of 83 for rows removed by steps despite protection (about 3 percent; the original run lost 2 of 1,021 protected plain accessions, 0.2 percent, so the allowance is wide). Also found greater than 1,019 and at most 2,847, and exactly 2,847 minus the five reasons (C1).

**C3 (null bound).** `truth_n_null_tested` is at most **49 plus `ruv_control_rows_left_out_merged`** (the truth nulls outside the control rows used, KIT-322 plan audit M7; the truth has 2,896 nulls, 2,847 on the list; the original run tested 1,384). **Declared featureKey rule:** a non-control row whose clean-up accession is a Majority-protein-ID member only of a listed row is keyed to that listed row (`kit-161/prepare.R:612-646`) and would add one tested truth null; the differential tables never leave the job, so this cannot be diagnosed afterwards, and **any excess over the bound fails the attempt** (no tolerance). It replaces the second clause of KIT-322 10.2 (M7). Precondition at the merge: KIT-322 H3 landed (the DA tables drop the control-row set, not the list spelling).

**C4 (secondary reading).** `frame_offset` `human_centred` reads "computed" on exactly the three declared rows (`none`, `groups_all_features`, `legacy_automatic`) and is absent on every other Cox row.

**C5 (M8), recorded, not a failure condition.** `ruv_control_count_kept_by_exemption` is expected to equal the `protected_kept` of the last protected filter, as in the original run (281 and 281, one sha256; IonStar 181 and 181). The record counts the union of the filters' kept sets, so when the two filters' `protected_kept_sha256` differ the expected value is at least the larger filter count and at most the sum (not the sum itself). The result (TRUE, FALSE or NA, with `kept_by_exemption`, `last_protected_kept` and both filters' counts and sha256 from `analysis-record.json`) is recorded beside the Cox rows. FALSE or NA opens the separate M8 ticket and does not void the Cox rows. (The harness check `supplied_kept_equals_last_protected_kept` stays as built; it reads FALSE where the union exceeds the last filter's set, which is then the M8 case, not a failed attempt.)

**Predictions, as observed (not failure conditions):**

| # | Quantity | Declared value |
|---|---|---|
| P1 | Frozen row carried unchanged (r0.5 row `cox / supplied_controls`) | outcome completed; **k = 1, within 1 of 0.9.1**; "TPR at or above the other options' (family effect), no comparison is made"; labelled (F3) "not comparable with options that test the controls", family size and positive share recorded; `n_null_tested` recorded beside every null measure (A1-07). Nothing in the frozen row is removed. |
| P2 | Null measures (pinned scorer, `scorer-cell.R:365-396`, `scorer-lib.R:996-1021`) | The class is `partly_controls`, never `all_controls` (2,847 of 2,896 nulls are listed). **Branch 1, no truth null tested (expected: the 49 outside nulls have no import id, 2,847 matched, 0 unmatched):** FDP, null call rate, null bias and RMSE and `null_error_summary` read `SC_VAL553_NONE_TESTED`: "not computable: no truth-null feature was tested in a cell that took the controls out (VAL-553)", and no `null_class_label` row is written. **Branch 2, one or more tested (a left-out merged row or a cross-keyed row):** the null measures are computed on that handful and labelled. The frozen text "not computable: the null class was the control list" cannot occur for Cox and is compared as observed. |
| P3 | Label row (only in branch 2) | "nulls = human only (controls = human); 49 of 2896 truth nulls are outside the control list, the other 2847 are controls, untested"; N = 49 exactly (it counts truth nulls outside the runner's list by `featureKey`, whatever the app does). The family label reads size = tested non-control rows. |
| P4 | Other Cox options | primary measures and fingerprints equal to the original run (identity above). |
| P4b | Supplied cell, as observed | `ruv_control_count_kept_by_exemption` greater than 281; supplied TPR reported as observed (the first run's 0.956 is void). |
| P5 | Runtime | Cox script about 777 s as before. |

## 6. The run commit

The counted scripts and the installed package are the tree of `package_commit`; the KIT-322 code is on staging and the kit-295 and kit-161 files are on the freeze branch. Construction (checklist 04, step 2): branch `kit-317-cox-run` **from `380ec6497`** (so one line of history carries the push record and spend rows), cherry-pick `kit-317-cox-amend`'s two commits, `git restore --source=b0a8e8e97a5a6afa0294ce429cee1852addbb981 --staged --worktree -- R DESCRIPTION NAMESPACE inst man src` (this deletes what KIT-322 removes, unlike checkout), then the commit that adds this text. the run commit is that commit's hash: written in the ledger row and the request, not in the commit. Checks: section 3 above (two `git diff --quiet`), `k317-hunk-table.py --check b0a8e8e97a5a6afa0294ce429cee1852addbb981 --out <scratch>` from the package root (never from `freeze/`, which holds the pinned `hunk-table.tsv`; the tool prints names and exits 1 when the list is non-empty: expected here), `python3 -I docs/qa/workflow-execution/kit/kit-317/freeze/k317-pin.py verify --table docs/qa/workflow-execution/kit/kit-317/freeze/pin-table.tsv --rev the run commit` expected to read **"200 rows, 5 mismatches"**: the four harness files (pin rows 129, 135, 181, 193) and `freeze/spend.tsv` (row 175). The frozen `freeze/pin-table.tsv` is never regenerated in the run commit (a regenerated table would show 0 moves); if `pins` is run, its output goes to a scratch path (`--out <scratch>/pin-table.tsv --unpinned <scratch>/unpinned-refs.txt`). The declaration is not a pin-table row, so verify does not show its change: the new hashes of the declaration file ( `declaration-092.md` goes from `be827dba...` to `161dd01f9a3b0487fc1ff4bd22b7e832e0833351d311bb50125c03e364c79622` and `freeze/spend.tsv` from `6db7c540...` to `ab87b6c384186f73694d802927edb2cfdd049f10ee20fbe3ad8c4457858a58bc` at `380ec6497`; the new hashes go into the results ledger row).

## 7. Sizing and spend

| Script | Measured (original) | Rule | Frozen request | Template |
|---|---|---|---|---|
| Cox script | 777 s | 7.4: 1.5 x measured + 10 = 29.4, so 30 min | 39 | **39 (kept)** |
| Score | 138 s | 7.4 score-job rule: 3 x measured + 10, from 30 to 90 = 30 | 30 | **30 (kept)** |

The set-up of r2 took 605 s. Expected job about 25 min (1.7 core-h). **Worst case at both timeouts plus set-up: about 79 min = 5.3 core-h**; 125.25 + 5.3 = 130.6 of 160. The G3 harness-test run (about 0.7 core-h) needs a named allowance in the ledger row (outside the 160, like the freeze tests). A slow runner (about 1.8 x) gives 23 min for the Cox script, inside 39.

## 8. Other supplied cells: carry on result values (A-16, KIT-322 plan audit M7 and VAL-699 M1)

Only Cox changes in numbers. The state differs for two cells:
- **IonStar (ion1-full, script 2):** 4,897 entries, none holding any default delimiter (space, `;`, `:`, `|`) or an isoform suffix; the clean-up keeps 5,813 rows in and out (no merge); found 3,424 are the entries left after the 1,820 rows the filters removed. Translation is the identity and the M1 left-out rule has nothing to act on: numbers unchanged.
- **TMT R0 (script 3):** 4,593 entries, same result; the clean-up keeps 4,633 rows in and out (no merge); 4,593 of 4,593 found. (The earlier argument "the merged-row rule applies only to translated entries" is wrong after M1; the no-merge row counts are the basis.)
- **State digests of both would differ if re-run** (the map is recorded whenever a list meets a rewriting clean-up, M7), so they are not carried by hash: **declared carried on result values**, with this evidence. Not re-run (about 2.3 core-h; hashes would differ anyway).
- p15 DIA and limpa: key kept, no map. SEQC, T-L4 (metabolomics) and the lipid sets: no clean-up. r3 `tmt_tech`: no counted supplied cell (its request has no supplied option). Lipid units carry two supplied cells (21 entries, found equal to listed).

## 9. Open points for the narrow re-audit

1. G1 at the merge (checklist): H3, the map holds every input key with `original` byte-equal to the import key, exact field names and types (reasons written for every supplied cell with a map in force, zeros included), the M1 count includes as-is rows, H4 evidence, `git diff --quiet 694cc9326 b0a8e8e97a5a6afa0294ce429cee1852addbb981^1 -- R DESCRIPTION NAMESPACE inst man src`.
2. The species test uses a loader of the real key-state shape, not `installKeyState`.
3. The cache must be under about 6 days old at the send (A-08, checklist).

## 10. Recorded, left untouched (A-19)

`kit-295/lifecycle.R:356` still reads `tryCatch(env$loadKeyState(data_dir)$species, error = function(e) NULL)` (the old one-argument call). `lifecycle.R` is a separate script and is not on the counted path (the counted requests run `counted.R` and `score-job.R`). Not changed.
