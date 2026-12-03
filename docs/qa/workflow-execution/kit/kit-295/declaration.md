# KIT-295 declaration (section 10): consolidated text for the freeze (2026-12-04)

Status: consolidated for Declaration read 5. The one open placeholder is the run-branch commit in section 1 (written at the freeze). Nothing counted has been sent. The declaration is committed with the counted-run predictions (`predictions.md`, `counted-predictions.tsv`) before any counted request is sent.

## 1. Binding

- **Bound release commit:** `5319416e` (the release commit after KIT-305 to KIT-308; `R/`, `DESCRIPTION`, `NAMESPACE` and `inst/` are unchanged from it to the staging head c2cdcd1e). `2fe37708` was an earlier candidate and is superseded.
- **Run branch:** `k295-redo-run`, the bound commit plus files under `docs/qa/workflow-execution/kit/` only. **Run-branch commit of the counted requests: `9df15aeb55d2739dd8b699ce3e216d2828bf8215` = `5319416e` + `docs/qa/workflow-execution/kit/` at the `kit-295` commit that carries this declaration (the freeze commit; its sha is in the hand-back and the ref); files outside `docs/qa/workflow-execution/kit/` identical to `5319416e` (`git diff --name-only 5319416e 9df15aeb55d2739dd8b699ce3e216d2828bf8215 -- . ':(exclude)docs/qa/workflow-execution/kit'` is empty); pinned files verified (section 8).** The staging tag v0.9.1 (78c4c7ba) has `R/` equal to `5319416e`; the binding stays `5319416e`.
- **The 14 counted requests** are sent from the files committed at the freeze commit (`counted-requests/`, `package_commit` = the run-branch commit above); the copies on the run branch still carry the placeholder, which is the only difference between the two trees for pinned files (37 of the 51 pins are files that live on the run branch and equal it; the other 14 are these requests).
- **Scorer pin:** branch `kit-295-scorer` at `a3bc422d5`, merged into `kit-295`, plus the scorer-side changes listed in section 5h and 5i with their file and line; the scorer's own test set is run on a runner at the freeze commit (63 or more tests, 0 failed).
- **Runner, scorer, configuration, generator, request and corrected-preparation pins:** the full SHA-256 table in section 8.
- **Precedence:** where `declaration-inputs.md` or `set-plans.tsv` differ from this declaration, this declaration governs. Superseded: items 7, 16 and 37 of `declaration-inputs.md` (sizing; the bound commit; SEQC supplied controls), and the SEQC exemplar cell and the `quartet_bal` protocol cell of `set-plans.tsv` (sections 5b, 5c and 5i). Both files are pinned in section 8.
- **Trial evidence:** the 2fe37708 lifecycles, the nine-lifecycle redo on 5319416e and the sealed-score rehearsal (14 requests, run at several run-branch commits, section 5j) are trial evidence; none of their measures is read as a result.

## 2. What the counted runs run

- Routes: `prot_dia`, `prot_dia_limpa` (PXD055981 `p15`), `prot_lfq` (Cox), `prot_lfq_fragpipe` (IonStar), `prot_tmt` (TMT `R0`), `tmt_tech`, `trx_screen` (airway, Quartet RNA, SEQC, Schurch), `metab_lc` (T-L4, designs A and B), `lipid_canonical` (ST002402, N1 and N2). Sets, units and options: the tickets KIT-296 to KIT-299 as revised 2026-12-03.
- Options per route: legacy Automatic, legacy Manual, `groups_all_features`, `technical_replicates` (where a replicate design is declared), `supplied_controls`, `first_pass_nulls`, `none`; limpa: covariates and correction modes.
- **`supplied_controls` is not applicable in transcriptomics on any set:** not on the Quartet and Schurch sets (item 37) and not on any SEQC site by the declared gate (section 5i, D4-06). Transcriptomics therefore runs the five options `legacy_automatic`, `legacy_manual`, `groups_all_features`, `first_pass_nulls` and `none` on every set; `supplied_controls` remains in proteomics, lipidomics and metabolomics.
- Seeds, contrasts, pre-RUV states and identity rules: the freeze records of KIT-160 to KIT-166 and KIT-168, `inputs.tsv`, `step-p-pins.tsv`, items 23 and 32.

## 3. Runner rules (declaration-inputs.md items 1 to 42)

Guard (15); analysis record and its size rule (22); identity (23, 32); induced failure and induced refusal (24, with section 5h (b) per family; the counted runs hold no induced cell); status of a refused cell (25, 27, 28); message patterns (33); da-counts (42); download rule (6); console and messages (5, 10); data licences (11 to 14). **Sizing (supersedes the 260 minutes of item 7):** the real limits are 280 minutes per script and 360 minutes per job; each counted script's timeout is 150 percent of its measured minutes plus 10 (at most 280), each score job's is three times its measured minutes plus 10 (at least 30, at most 90), and the generator refuses a request whose script, score and 15 minutes of set-up exceed 345 minutes (`make-counted-requests.py`).

## 4. Facts declared with their labels

- F1, KIT-162: UPS entries from the fallback build, F1 not recorded (35). F-T: desk read holds; `tmt_tech` declared (36). F-S passed and F1 of KIT-163 answered (37). G-M2b: no reference batch named (39); G-M2a: inferred (39). G-L8: Supplementary Data 7 areas (41).
- **Item 38, the 11 supplied metabolomics controls:** section 5h (c). **Item 24, the induced refusal:** section 5h (b).

## 5. Requests and spend

Fourteen requests, one per route or level group (R1 split by route, R4 into `quartet_bal` and pairs versus batches, R5 into airway and SEQC versus Schurch, R6 into A15 and C0, C2 and H, R7 to R9 by ST002402 level group), each sized from the measured seconds of the sealed rehearsal.

| Request (file) | Script timeouts (min) | Score timeout (min) | Job sum with 15 min set-up | Planned core-h |
|---|---|---|---|---|
| `k295-counted-r1a-dia.json` | 106 | 30 | 151 | 5.33 |
| `k295-counted-r1b-limpa.json` | 117 | 30 | 162 | 5.78 |
| `k295-counted-r2-lfq-tmt.json` | 39, 52, 42 | 30 | 178 | 5.57 |
| `k295-counted-r3-tmt-tech.json` | 42 | 30 | 87 | 2.48 |
| `k295-counted-r4a-trx-quartet-bal-pairs.json` | 143 | 89 | 247 | 6.95 |
| `k295-counted-r4b-trx-quartet-batch.json` | 151 | 71 | 237 | 7.33 |
| `k295-counted-r5a-trx-airway-seqc.json` | 16, 65 | 47 | 143 | 3.73 |
| `k295-counted-r5b-trx-schurch.json` | 44 | 30 | 89 | 2.56 |
| `k295-counted-r6a-metab-a15-c0.json` | 120 | 30 | 165 | 5.93 |
| `k295-counted-r6b-metab-h.json` | 174 | 30 | 219 | 8.34 |
| `k295-counted-r6c-metab-c2.json` | 67 | 30 | 112 | 3.58 |
| `k295-counted-r7-lipid-s01.json` | 239 | 30 | 284 | 11.21 |
| `k295-counted-r8-lipid-s23.json` | 280 | 30 | 325 | 13.46 |
| `k295-counted-r9-lipid-full.json` | 66 | 30 | 111 | 3.53 |

Total planned: 85.78 core-h (from the measured seconds; the rehearsal spent about 144.1 core-h by job wall time including the re-sends and the six SEQC diagnostics).

Spend of the rehearsal: about 144.1 core-h by job wall time (upper bound), under ceilings of 110, 150 and 170 core-h, each raised and recorded before the send it covered (VAL-537); the redo before it cost 64.4 core-h.

## 5b. Per-set plan (Declaration read 2, item 4)

`set-plans.tsv`: one row per set with the route and option class, nuisance columns and types, replicate groups, the run-rank derivation, frames, truth adapters, flags, seeds and exemplar candidates. **IonStar run order:** the raw-file names have not been read for an order and none is assumed; `ion1` runs with no recorded nuisance factor (`plan-config.tsv` row `^ion1`); a later order would be a new declaration before any use. **Quartet protocol reading (D4-07): a stated limit, not derived.** KIT-297 3.2 declares a second nuisance reading, protocol with two levels. The Quartet design file carries no `protocol` column (`nuisance_missing = protocol` on every `qbal` and `qpair` plan row); the runner drops a declared reading whose column the design lacks, and the counted runs do not derive protocol from the batch names. The protocol reading is therefore not computed for `quartet_bal` and `quartet_pairs`; only the batch reading is.

## 5c. SEQC exemplar labels (RETIRED, D4-06)

The draft SEQC exemplar labels are retired: the transcriptomics exemplar is `quartet_bal` by 9.2 item 4 (section 5i), and the 9.4 item 16 `quartet_bal` labels apply. The near-oracle mark on SEQC supplied controls is moot because no SEQC supplied cell runs.

## 5d. Corrections made at the first real call, before any counted run (Declaration read 3 part 2 audits them)

1. **KIT-160 `readSheetAmounts` (ledger VAL-543).** The frozen preparation read the amounts block J49:N60 of the deposited design sheet as five numeric columns; the deposit holds the mix label in J ("H1E-B") and the four amounts K562, E. coli, HeLa and yeast in K to N, with no ratio column. The reader now takes the label from J, the amounts from K to N, computes the ratio as yeast / E. coli and matches rows to the mixes by label (hyphen to underscore). The section 5.3.1 and lifecycle assertions are unchanged. `kit-160/prepare.R` sha256 before `837a2cb996a4c0b897aceb9dcf15d355ce2cdd7cdc5158dc2fcc3921f27b8d5f` (d9ddb6ee2), after `9bcb765faa6e9fba10942e4001ec5b208df9931e5a0d26f54f3edf7b5bf2e580`. The five reference ratios the ticket prints equal yeast / E. coli of the deposited amounts (a desk read of the cached design-sheet values, design amounts and no run data): H1E-B 0.4862987192, H1E-C 1.6938110015, H1E-D 3.3722905827, H1E-E 4.9673512121, H4E-E 4.9094993 (the ticket's 4.9095 to 1e-4). No declared value changes.
2. **p15 primary-group names.** The config declared the primary as `E` against `C`; the deposited group names are `H1E_E` and `H1E_C` (the lifecycle unit `lc-full` has H1E_F, H2E_A, H2E_E, H3E_E with primary H1E_F against H2E_E). ONLY THE GROUP NAMES changed: the declared mixes E and C did not.

3. **KIT-163 corrections found by the sealed rehearsal (ledger VAL-546).** `kit-163/prepare.R` (full SHA-256 in section 8) reads the TaqMan columns `A1_value` to `D4_value` (detection `A1_detection` to `D4_detection`, levels A and P), and declares the SEQC lanes as technical replicates with a `replicates` column (the library 1 to 4). Before: `719b7c59cf94b6d3d4a6aca01d6e8751e4cf26099fd796d222bab3b14111a980`. `kit-163/prelook.md` (d) carries both rows; no count could have informed either (the first was a column-name read of the public object, the second an abort at the app's design step).

3. **KIT-163 corrections found by the sealed rehearsal (ledger VAL-546).** `kit-163/prepare.R` (full SHA-256 in section 8) reads the TaqMan columns `A1_value` to `D4_value` (detection `A1_detection` to `D4_detection`, levels A and P), and declares the SEQC lanes as technical replicates with a `replicates` column (the library 1 to 4). Before: `719b7c59cf94b6d3d4a6aca01d6e8751e4cf26099fd796d222bab3b14111a980`. `kit-163/prelook.md` (d) carries both rows; no count could have informed either (the first was a column-name read of the public object, the second an abort at the app's design step).

3. **KIT-163 corrections found by the sealed rehearsal (ledger VAL-546).** `kit-163/prepare.R` (full SHA-256 in section 8) reads the TaqMan columns `A1_value` to `D4_value` (detection `A1_detection` to `D4_detection`, levels A and P), and declares the SEQC lanes as technical replicates with a `replicates` column (the library 1 to 4). Before: `719b7c59cf94b6d3d4a6aca01d6e8751e4cf26099fd796d222bab3b14111a980`. `kit-163/prelook.md` (d) carries both rows; no count could have informed either (the first was a column-name read of the public object, the second an abort at the app's design step).

3. **KIT-163 corrections found by the sealed rehearsal (ledger VAL-546).** `kit-163/prepare.R` (full SHA-256 in section 8) reads the TaqMan columns `A1_value` to `D4_value` (detection `A1_detection` to `D4_detection`, levels A and P), and declares the SEQC lanes as technical replicates with a `replicates` column (the library 1 to 4). Before: `719b7c59cf94b6d3d4a6aca01d6e8751e4cf26099fd796d222bab3b14111a980`. `kit-163/prelook.md` (d) carries both rows; no count could have informed either (the first was a column-name read of the public object, the second an abort at the app's design step).

## 5e. Scoring scope: features without a unique truth key (DECLARED BEFORE ANY COUNT IS SEEN; added 2026-12-03 from the redo's coverage counts only)

**What the redo showed (counts only).** The preparations map an app feature to a truth key by their own `featureKey` (the package keeps one accession per protein group, KIT-160 5.3.4). A feature whose identifier maps to NO unique key, or to more than one, has status `unmapped` or `ambiguous`. In the redo's `none` cell: DIA `lc-full` 5,114 tested features, 4,668 mapped, 0 unmapped, **446 ambiguous (8.7 %)**; limpa `lc-full` 6,411 tested, 5,776 mapped, 0 unmapped, **635 ambiguous (9.9 %)**; Cox 384 unmapped marked of its table; IonStar, TMT and the other sets 0. The counts above are lifecycle facts of the lc-full unit (the lifecycle set `lc`), not of p15; the counted p15 coverage is read at the counted run and reported as the same two counts.

**The rule (the ok-only key rule, R3-10).** Only a feature whose key status is `ok` keeps its truth key. Any other feature gets the marker `unmapped:<identifier>`, which can never equal a truth key. This is fixed now and is not changed after a count is seen.

**How such a feature enters each measure.** It is TESTED and CALLED like any feature: it stays in every option's matrix, in the DA table, in the call counts of the table twin and in the pre-RUV identity hash. It is NOT SCORED against the truth:
- **FDP (6.4.1):** the denominator is the calls on features with a truth class (a positive or a null); a call on a marked feature is counted separately as "calls outside the reference" (`calls_outside_reference`), never as a false or a true call.
- **TPR:** the denominator is the positives (truth keys with a known sign) that the baseline `none` tested; a marked feature holds no unique key, so it can never be a positive and is outside the denominator.
- **Fold-change bias and RMSE, the E. coli frame offset and its centred error:** computed over positives and nulls that carry an expected value; marked features carry none.
- **Null rates and the true-null share:** the null rate is over truth nulls; the true-null share is a share of tested features, and is written only where every tested feature has a class (`null_class_complete`): with marked features the DIA and limpa sets are NOT complete, so the share is reported as "not applicable: n tested features have no unique truth key" with n (the same count as the ambiguous plus unmapped count), never as a share over the mapped features alone. The count of marked features (`n_unmapped_keys`) is written for every cell and every set.
- **Measures that do not use the truth** (separation, silhouette, partial R squared, PVCA, agreement between options, p-value calibration, RLE, LISI) use ALL tested features, marked or not.

**Why this is not a choice after a count.** The rule is the preparation's own key status (one accession per group) applied as written in KIT-160 5.3.4 and KIT-161 to KIT-166; the counts above are lifecycle counts of coverage, not of calls; no call count has been seen. If a counted set shows a coverage far from the redo's (more than 5 percentage points of marked features), it is reported with its count; the rule does not change.

## 5f. Counted-run preparation (committed, NOT pushed to run-tests; the send waits for the freeze and the coordinator's word)

`counted-plan.tsv`, `spend-restated-redo.tsv`, `counted-predictions.tsv` (SEQC `supplied_controls` is predicted "not applicable (gate)"), the 14 files of `counted-requests/` (`K295_SCORER=score`; the package commit is the placeholder `<BOUND-RUN-COMMIT>` until the freeze) and the generator `make-counted-requests.py`; the per-unit driver `counted.R` is generated from `lifecycle.R` by `make-counted.py` (a counted unit has no alone, induced-failure, induced-refusal or trace cell).

### 5g Job-log disclosure (Declaration read 3, P2-09)

Logs of the nine-lifecycle redo contained call-count lines; not read by anyone. Counts of matching lines over the 25 redo run logs (counted with `grep -c` on the downloaded log archives; no line shown or read): narrow pattern (`significant (genes|proteins|metabolites|lipids|features)`, `Glimma: Highlighting`, `differentially (expressed|abundant)`) = 0 lines; full masking pattern (`significant|glimma|highlight|differentially|[( ]up[, ].*down|[0-9] up\b`, case-insensitive) = 135 lines (5 in each of 23 runs, 10 in each of 2). Whether those lines carry call counts is not known and will not be checked. The first dress rehearsal never started (dispatcher rejected upper-case request names), so it produced no logs. From the next rehearsal on, `k295MaskLines` masks all digits on any re-printed app line matching the full pattern.

## 5h. Records folded in from Declaration read 3 part 2

**Scorer-side changes (listed for Declaration read 4; made on `kit-295` only, `kit-295-scorer` untouched):** (1) `scorer/scorer-lib.R:619`: `n_unmapped` in `scTruthAccuracy` adds the tested rows whose key starts `unmapped:` (the runner's key remap marks a feature with no unique truth key that way, and the adapter is then `identity` and counts 0). (2) `scorer/scorer-cell.R:26`: the `n_unmapped_keys` attribute adds the same count (finite p, key starts `unmapped:`). (3) `scorer/scorer-cell.R:342`: the true-null share's status reads "the reference defines no complete null class (n tested features have no unique truth key)" with n. (4) `scorer/scorer-cell.R:345-346`: the feature-resampling interval is written for TPR in modes `quartet_rna` and `tl4` too, for FDP only in `standard`. Known-answer tests: `scorer/tests/test-scorer-cell.R` (two tests added); the scorer's own set: 61 tests, 0 failed.

**P2-06 (a) Features without a unique truth key (the ambiguous-key exclusion).** The rule is KIT-160 5.3.4 (an app protein group that maps to more than one `Protein.Group`, including groups the package merged, is `ambiguous`; one with no group is `unmapped`); 6.4.1 takes keys, classes and universe from the cited ticket. Such features are tested and called but not scored against the truth (5e). In the redo's `none` cell, DIA excluded 446 of 5,114 tested ids (8.7 %) and limpa 635 of 6,411 (9.9 %); FDP, TPR (denominator: the ok-keyed positives that `none` tested) and the fold-change error are over the uniquely keyed features only. **Caption for F-J and F-K: "DIA and limpa are scored on different feature universes."**

**P2-06 (b) Item 24, the induced refusal, per family.** Lipidomics: two real identifiers from one assay give the per-assay refusal. Metabolomics: two absent identifiers (two real identifiers are a valid list since KIT-307, the kernel accepts them with k 0, kept on record as an unfavourable instrument result). Both refusals have class `omics_ruv_controls_unmatched`. The kernel's own k refusals (`omics_ruv_factors_refused`, `ruv_k_not_estimated`) are NOT induced on real data; they were shown on the fixture only (LC-02): a stated limit. The naturally occurring refusal `omics_ruv_insufficient_controls` (metabolomics `legacy_manual`) is observed. The induced refusal is a lifecycle cell; the counted runs have none.

**P2-06 (c) Item 38, the T-L4 supplied controls.** The 11 spiked standards of the T-L4 design meet the shipped intensity filter at the step `metab_intensity_filtered` (R/func_metab_qc_filtering_helpers.R:17-67, `omicsIntensityFilterKeep` R/utils_workflow_omics_declarations.R:369); 7 are removed before RUV (the names are those of the ticket's public table: ledger VAL-541). The 4 that survive are cholic acid, deoxycholic acid, ursodeoxycholic acid and indoleacetic acid (three bile acids and one indole). The supplied cell uses those 4 and completes with k 0, which is equivalent to RUV off. Limit: the T-L4 `supplied_controls` result says nothing about KIT-166's 11-standard design. Quirk row Q-metab-005 (category default, severity needs_workaround, candidate action owner_decision or help_text).

**P2-06 (d) IonStar run order.** KIT-161's preparation carries the raw-file column as `raw_file` and states that acquisition order is not decided (kit-161/prepare.R:231). The raw-file names have not been read for an order and none is assumed: `ion1` runs with no recorded nuisance factor (`plan-config.tsv` row `^ion1`, nuisance_cols empty); W-based options read their W only as a design-matrix output. If the names show an order later, it is a new declaration before any use.

**P2-02, P2-03 and P2-16 plan flags.** `pair_rule = level` for `^C[0-9]+_[0-9]+$` (T-L4 C0 and C2 separately, 45 pairs each). `bootstrap` (feature resampling, 6.4 (ii)) TRUE for `qbal`, `schurch-full` and `A15` (and the non-counted Z168, Z156) and FALSE for SEQC (multi-unit, across sites: no feature resampling declared), the Schurch draws, Quartet pairs and batches, the C and H units; the TPR interval is also written in `quartet_rna` and `tl4` modes.

**P2-11 and P2-12 SEQC.** The supplied cell at a SEQC site runs only if at least 20 of the 23 ratio-1 ERCC ids remain after the route's expression filter; otherwise the site reports "not applicable: n < 20 ratio-1 ERCC after the expression filter" with its n. The ERCC truth is the A against B contrast only (the contrast the ratio-1 subgroup and the expected ratios are declared for).

**P2-07 the rehearsal (sealed-score).** Every measure is computed in a private folder of the job; only these leave it: `sealed-counts.tsv` (metric rows per measure and status), `sealed-totals.tsv`, `sealed-files.tsv` (row counts of the set-level files), `set-unpaired.tsv`, `pairing-check.tsv`, `plan-columns.tsv`, the names, controls and plan checks. `metrics.tsv`, `da-counts.tsv` and the set-level value tables stay private and are not exported. App log lines that match the full masking pattern have their digits masked (5g). Predictions: `predictions.md`, section "Declaration read 3, part 2: the fixes and the sealed-score rehearsal". Spend: redo 64.40 core-h of 75; this rehearsal ceiling 110 core-h (raised under VAL-537 before the send; planned 81.7).

**P2-08.** Pairing known-answer test (run 47069254899, 2026-12-03): PASS, 34 pure tests and 20 pairing expectations, 0 failed, about 0.8 core-h.

**P2 addendum 2026-12-03 (found by the sealed-score rehearsal; declared before any count is seen).** (1) `kit-163/prepare.R` `taqmanTruth` now matches the deposited TaqMan columns `A1_value` to `D4_value` (before the assumed pattern matched none): sha256 before `719b7c59cf94b6d3d4a6aca01d6e8751e4cf26099fd796d222bab3b14111a980`, after `b1feb92b452ee7765c7cbc22d22e0c2ae7154316e827b3a253490f448f77f3e6`; the detection columns are `A1_detection` to `D4_detection` with levels A and P; `prelook.md` (d) of KIT-163 carries the row. The failure had stopped the whole KIT-163 truth (Quartet, SEQC and Schurch) because `buildTruth` built all components in one call; the runner now builds only the components the request needs (`k295TruthComponents`). (2) A truth shared by the units of a job is written once; SEQC units have per-site truth folders (the ERCC ids differ by site). (3) The check `induced_refusal_ends_at_norm_with_class` is NA in counted mode (no induced cell exists). (4) KIT-166 `c_levels` is an integer vector (the counted R6 requests failed in 16 seconds on a character vector). (5) A cell that does not complete writes `failure-text.txt` (error-like lines, digits masked).

**Scorer-side change 5 (VAL-545, owner request made after the KIT-311 audit; before any counted result).** `truth_recall_at_precision` (detail `0.98` and `0.95`, with `truth_recall_at_precision_n_called` and `truth_recall_at_precision_p` beside it): `scorer/scorer-lib.R:677` (the ranked rows `recall_rows` returned by `scTruthAccuracy`) and `scorer/scorer-lib.R:953` (`scRecallAtPrecision`: raw p ascending, ties by |log2FC| descending then key; population: tested features with an ok truth key and a changed or null class; the largest recall among cuts whose precision reaches the target; "not reached" if none; not computed if no changed or no unchanged feature is tested); `scorer/scorer-cell.R:345` (written for mode `standard` and truth ids `k160`, `k161` and `k161share` only: the changed/unchanged species and share truths; not `k161fold`, not k163, k165 or k166; its own error handler writes a single not-computed row). Known-answer tests: `scorer/tests/test-scorer-truth.R` (exact case, ties, not reached, empty truth) and `scorer/tests/test-scorer-cell.R` (ids and modes); the scorer's own set: 63 tests, 0 failed. The value is computed inside the job; in the sealed rehearsal only the row counts per status leave it.

(6) `kit-163/prepare.R` `workflowCall` now declares the SEQC lanes as technical replicates and passes `replicates` (the library 1 to 4): the SEQC cells ended at the app's design step before this change and complete after it (diagnostic runs 47084851166, 47087464476, 47090101331). `prepare.R` sha256 after all 2026-12-03 changes `4c723a01e132e8112305a8c1039a05c16594662138381332c27eed72a2c6f65b`; `prelook.md` (d) of KIT-163 carries both rows. Methods-relevant: for the ledger.

## 5i. Declaration read 4: repairs and rulings (2026-12-04)

- **D4-01, transcriptomics legacy W.** The legacy cells (RUVs grid) keep W_1..W_k in the state's design matrix (`R/utils_workflow_trx_declarations.R:498`); the runner now reads it for `legacy_automatic` and `legacy_manual` (`k295-cell.R:323` `k295WantsWFromDesign`, used at `k295-cell.R:624`). Test: `tests/test-k295-pure.R` "D4-01".
- **D4-02, k 0.** A W-in-model cell whose assay has k 0 is scored with no W (the none model on the test values; the sensitivity representation equals the test values) and labelled "k 0" by a `w_status` row and the detail "sensitivity k 0" (`scorer/scorer-cell.R:162` to `:178`). Test: `scorer/tests/test-scorer-cell.R` "D4-02". Scorer-side change, listed for Read 5.
- **D4-03, quartet_pairs primaries.** One config row per donor (`^qpair-.*-D5$`, `-F7$`, `-M8$`: primaries `D5,D6`, `F7,D6`, `M8,D6`, `plan-config.tsv:12` to `:14`). Test: "D4-03" over the pre-flight unit ids.
- **D4-04, the shadowing `n`.** The supplied-count helper is `as_int` (`lifecycle.R:424`, `counted.R:432`); `n` stays the ticket number. Test: "D4-04" scans both sources.
- **D4-05, requests.** All 14 counted requests regenerated from the measured seconds, pinned in section 8; R8's job sum is 325 minutes (script 280, score 30, set-up 15), inside the 345 assertion, so R8 is not split. Test: "D4-05" over the files.
- **D4-06, the SEQC gate outcome.** The gate (at least 20 ratio-1 ERCC ids after the expression filter, else "not applicable: n < 20 ratio-1 ERCC after the expression filter") was declared in KIT-297 3.3 r1.1 and item 14 and implemented before the sends (P2-11). The rehearsal's coverage counts at the six sites (AGR, BGI, CNL, COH, MAY, NVS) were 18, 16, 17, 16, 18 and 18: counts of identifiers, not results. Consequences: (1) `supplied_controls` is not applicable in transcriptomics on every set; (2) the full option list of 9.2 item 4 after the gates is the five options every transcriptomics set runs, and the exemplar is the set with the most samples, `quartet_bal` (126 samples); `plan-config.tsv` has `exemplar_candidate` TRUE for `qbal` and FALSE for `seqc` (test "D4-06"); (3) `counted-predictions.tsv` carries the SEQC supplied rows as not applicable.
- **Scorer test count.** The D4-02 test brings the scorer set to 64 tests (the fail-first record `rehearsal-record/d4-failfirst/scorer-tests.tsv`); the 61 and 63 quoted in section 5h are earlier counts.
- **D4-07, Quartet protocol:** section 5b (a stated limit).
- **D4-08, overlap labels.** `shares` is computed on the batch (`k295AddPairing`), so the readings are labelled "pairs sharing no batch" (stricter than the run or library 6.4.2 names). Rehearsal counts: `quartet_pairs` 27 of 66 pairs share no batch (39 share); `quartet_batch` 210 of 210; T-L4 H 10 groups of two halves, all share no batch; **T-L4 C: not computed: every pair shares a batch** (45 of 45 at C0 and at C2). 6.4 (i) labels every unit set "not independent replication".
- **D4-10, VAL-545.** A changed feature counts as recalled whatever the sign of its estimate (class-based, as the source's precision-recall); this differs from TPR, which requires the sign. The Cox path `k161` (the KIT-311 target) was not run on real data in the rehearsal (R2 ran on a commit before the measure); it shares the function proven on `k160` in R1a and R1b (72 computed rows each) and by the known-answer tests. The measure is also written for `k160` and `k161share`, declared before any result.
- **D4-11, the rehearsal record** is committed (section 5j); R4a-3 is recorded in `predictions.md` and `runs.tsv`.
- **D4-12, the sealed proof** of the repairs: `predictions.md` (section "D4-12") and `rehearsal-record/d4-proof/`.

## 5j. Rehearsal record (counts only), one folder per final request

`rehearsal-record/<request>/`: `scripts.tsv` (seconds), `sealed-totals`, `sealed-counts`, `sealed-files`, `pairing-check`, `set-unpaired`, `plan-columns`, and per unit `checks`, `scorer-wiring`, `schema-check`, with the list of units that logged a truth-write error (resolved by D4-04). No `metrics.tsv`, `da-counts.tsv` or console log is committed.

| Request | Rehearsal run id |
|---|---|
| `r1a-dia` | 47102766257 |
| `r1b-limpa` | 47102771577 |
| `r2-lfq-tmt` | 47073839142 |
| `r3-tmt-tech` | 47073845040 |
| `r4a-trx-quartet-bal-pairs` | 47136956882 |
| `r4b-trx-quartet-batch` | 47098988177 |
| `r5a-trx-airway-seqc` | 47100560195 |
| `r5b-trx-schurch` | 47092765208 |
| `r6a-metab-a15-c0` | 47099608133 |
| `r6b-metab-h` | 47076800755 |
| `r6c-metab-c2` | 47099613387 |
| `r7-lipid-s01` | 47073878532 |
| `r8-lipid-s23` | 47073883425 |
| `r9-lipid-full` | 47073888583 |
| `d4-proof` | 47159556902 |
| `d4-failfirst` | 47159281335 |
| `d4-pass-2` | 47169979846 |

## 6. Predictions

Committed with this declaration: `predictions.md` (the redo, the rehearsal, the repairs) and `counted-predictions.tsv` (per route, set and option: outcome class, k, with the SEQC gate outcome); these are the D-06 predictions the counted runs are read against.

## 7. Open before the freeze

Nothing is open in this text. The run-branch commit is written in section 1 and the pass run `k295-d4-pass-2` (run 47169979846) is recorded: pure set 51 tests and scorer set 64 tests, 0 failed and 0 errors in both (`runs.tsv`, `predictions.md`, `rehearsal-record/d4-pass-2/`). Remaining: the coordinator's verification and word before any counted request is sent.

## 8. Pins (full SHA-256 at the commit that carries this declaration)

| File (under docs/qa/workflow-execution/kit/) | SHA-256 |
|---|---|
| `kit-295/k295-lib.R` | `18570182ae596f92db6eaed7932d985d1a633df13f359ef3c257ee1e1bfa9412` |
| `kit-295/k295-cell.R` | `b28d904c7974e30f9986f81cb00d66c151f04f32dc649b9832f65b6c82af1bc2` |
| `kit-295/lifecycle.R` | `327b866b26fce244e891363985a98403fef7bbb2e9a5e71f1cb6cfac1c00c14c` |
| `kit-295/counted.R` | `3091e8cdefb05b2aa326a38c01f7498e8a7bddf7b6efc5bb3eda47a1f21b26d6` |
| `kit-295/plan-writer.R` | `fb40e559ff8fe78b520b5dbc301d9789234c4627c8195046e76995ead0e76ebd` |
| `kit-295/score-job.R` | `b61e5d4424614c00107e4a706e1f46d77625a917b1940b08d88429cf03dd4a84` |
| `kit-295/names-check.R` | `d87a3edcdf5da0457d62e05342ebfd11fc5a70f6ad0d25663024b4f8177210ce` |
| `kit-295/names-controls.R` | `1025c719c92bd32937c09c0652b28b25096da3aba937ca8b157808225fbde60f` |
| `kit-295/truth-160-check.R` | `0fda66ebef0a1f8c645bc24e9ec411b5c956c5983ecbd30c641821854a60fc25` |
| `kit-295/truth-163-check.R` | `e9a5712bc4b219730aad98889d0db4da05649cb5da6cfce87f674983ae6919db` |
| `kit-295/make-counted.py` | `bbbdb81379e2176fe19c7a11a15319b92cf4066937ab602bb3000c5eb8bdded2` |
| `kit-295/make-counted-requests.py` | `b255974614942be518aa7ec65767cbda510af26b7d55d8647bf6af1387e17454` |
| `kit-295/plan-config.tsv` | `81ab124e32520000299da3fe40eb6024b4f7b1f767f3c623ea5ee0c2fba93f3f` |
| `kit-295/message-patterns.tsv` | `c4788d327c25f64d8b23667b488c5981d22fd95d9fe545220ecf14a9114fd956` |
| `kit-295/run-pure-tests.R` | `fdaf97aae97ea87379fa17a20f9b4636057bd875b732475239fd7070f4fd3dfe` |
| `kit-295/tests/test-k295-pure.R` | `b5d93e34b2428d46209a0dcd03de4b809c9586918cae5140be624a4a2ef5d243` |
| `kit-295/tests/preflight-unit-ids.txt` | `cb14cf6fd86b19d35ada2f8bf78aafcac9e6900cfc7daf4c56ee39b52c8b6808` |
| `kit-295/scorer/scorer-lib.R` | `e172ef8c0e6bfc98bbe13a8da28460fc86a86817f6ee95e7849301e358b27bab` |
| `kit-295/scorer/scorer-cell.R` | `e29a0bfe73197e3516c3bf69247e361787a5852a8d1edf70975ce7a8a3c6569b` |
| `kit-295/scorer/scorer-set.R` | `83729a366b69c9f01cbff5ab5c5d3e9b87d14527f081cef822e5feffb2ed246d` |
| `kit-295/scorer/scorer-run.R` | `26001244b521f6c2220c1e13972cbe8d954bfea7eb6ac92ce1597443d68c2769` |
| `kit-295/scorer/run-scorer-tests.R` | `ef5519cf5b5eacee3d75c2b908db237785b631ea8f11a114a67cf67d137c17d9` |
| `kit-295/scorer/tests/test-scorer-cell.R` | `a978cfbb85673ca56793670a10dc2ac2434c12655a71ab06435c9e16cc8f37e3` |
| `kit-295/scorer/tests/test-scorer-truth.R` | `a7edb2f7201403bec67a0b2cbfa69452044a7c893df2a071a7a690b0bc141a4f` |
| `kit-295/step-p-pins.tsv` | `bd714437ea73cad73efae0029a2ea2f8df3d0cf43f94a6f7a5e7bf0c1126c840` |
| `kit-295/set-plans.tsv` | `ddc8f45b0ae9e5cf361664dc655fed1b9527b15ef80f803fdab388285a5ff95b` |
| `kit-295/declaration-inputs.md` | `1462db2d5fcc1ab1f39de56cdfbee4db94e65666e175c09133ee21157e88d4d9` |
| `kit-295/counted-plan.tsv` | `f1bbb8fed49122c3ec084356bb1305da78f1593fa793860764f2b8278a91d8bc` |
| `kit-295/counted-predictions.tsv` | `d56c3b3f2a613c6c484412e0b1dfa1a9741a6a39e0dbabb4757e0d42180e9041` |
| `kit-295/spend-restated-redo.tsv` | `c75f1e4b4d6d7be021da1a5def1a580bf8d1f6a022121eac239d39d8c8f700ac` |
| `kit-295/counted-requests/k295-counted-r1a-dia.json` | `e8ba0c0a89436e1db4ff822fa678a7a5a468524b78cd21eb2bb33e661641f6cf` |
| `kit-295/counted-requests/k295-counted-r1b-limpa.json` | `5cdd1fb85870af2f3d344eb74787d172b3d9727993fb44be3fb5966fa5531742` |
| `kit-295/counted-requests/k295-counted-r2-lfq-tmt.json` | `8ad63c64eebfdf209e26a53ba2fd88dae9c3774f22f0830bcec79c9582df0beb` |
| `kit-295/counted-requests/k295-counted-r3-tmt-tech.json` | `b84b4001833dd82e7287d9628315bee7b9c4bfd23faccd3102ce12df48a59d67` |
| `kit-295/counted-requests/k295-counted-r4a-trx-quartet-bal-pairs.json` | `6130272b79588f3a136b395801d2c448dbbd9b5f1a7486ef439cc167d10d0d5e` |
| `kit-295/counted-requests/k295-counted-r4b-trx-quartet-batch.json` | `a6ab112c8166a4b6f7f78656a730a0fca494ca12427b0ec9767f8e916a5a986f` |
| `kit-295/counted-requests/k295-counted-r5a-trx-airway-seqc.json` | `e3153ed0ae853b724bcdb903eed67f6ca75ce6d71bb3e0ea26f4d874384502b9` |
| `kit-295/counted-requests/k295-counted-r5b-trx-schurch.json` | `5538bb44f4f66f0cf246dd564e523ceabb270ec1e6a75726c66798bc61e2b799` |
| `kit-295/counted-requests/k295-counted-r6a-metab-a15-c0.json` | `6f07a96ce5f8d736dd0f07109f6016b63288956a8258a22ba693af9b87d239bb` |
| `kit-295/counted-requests/k295-counted-r6b-metab-h.json` | `a89b43bd61cefc1384583cd4bd4f8506fb379c1902b049e9c320709af49b6ac6` |
| `kit-295/counted-requests/k295-counted-r6c-metab-c2.json` | `6b0da0cba91677bb2bcb78d837030a6204dc5ccd33f243cef18093c16f22e18c` |
| `kit-295/counted-requests/k295-counted-r7-lipid-s01.json` | `31eb459655ffa660f0f15dc8e2e0bb68c5769cd11ce24dbaa313860029ce80bb` |
| `kit-295/counted-requests/k295-counted-r8-lipid-s23.json` | `2a24f07fbdc2afbb9a8bec07053ced5743b9c035ce397a72806b8c818296a32d` |
| `kit-295/counted-requests/k295-counted-r9-lipid-full.json` | `ef41bc4015200e24d53a64272e957ca0610408c83da77abde04e3140c9494ea6` |
| `kit-160/prepare.R` | `9bcb765faa6e9fba10942e4001ec5b208df9931e5a0d26f54f3edf7b5bf2e580` |
| `kit-160/tests/test-prepare.R` | `e2016a834795ec1f6a50fb42c5567a5c69996ec49a141db1a5756bb2953878f7` |
| `kit-160/prelook.md` | `70c7f00cd0f0382f97a259e4b478001f2aaa83c1e56a144eafdbd18005d2d1d5` |
| `kit-163/prepare.R` | `4c723a01e132e8112305a8c1039a05c16594662138381332c27eed72a2c6f65b` |
| `kit-163/tests/test-prepare.R` | `12a0bd361c0499dba3a36249d0d5cada608b5fbe8491742d3f2779a71c4a656d` |
| `kit-163/prelook.md` | `170686240a83b628b37e104af25f43c8450524ef6bc7c12bcf5266a5f12519f3` |
| `kit-295/ticket-snapshots.sha256` | `2c63c3466b71922cb6112eac46ab9e95e322f36eadc2c5d6fe2f246f9cb3126e` |
