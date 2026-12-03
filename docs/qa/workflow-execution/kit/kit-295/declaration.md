# KIT-295 declaration (section 10): DRAFT for the freeze (2026-12-03)

Status: DRAFT. Nothing here is frozen. Placeholders are marked `<...>`. The declaration is committed, with the counted-run predictions, before any counted request is sent; the auditor reads it (Declaration read 2) and the scorer audit (D-01, D-07).

## 1. Binding

- **Bound commit:** `<NEW RELEASE COMMIT, TBD>` (the release commit after KIT-305, KIT-306, KIT-307 and KIT-308; VAL-523 to VAL-526; to be relayed). Run branch: that commit plus files under `docs/qa/workflow-execution/kit/` only. R/ is frozen from the redo to the counted runs (item 16 update).
- **Scorer pin:** `<SCORER COMMIT AND SHA-256 OF THE ANALYSIS SCRIPTS: branch kit-295-scorer, D-01; pinned after its audit>`.
- **Runner pin:** `<kit-295 commit and SHA-256 of k295-lib.R, k295-cell.R, lifecycle.R, message-patterns.tsv at the freeze>`.
- **Trial evidence:** the 2fe37708 lifecycles (eight runs, FT-7, FT-7b) are trial evidence and do not carry over.

## 2. What the counted runs run

- Routes: `prot_dia`, `prot_dia_limpa` (PXD055981 `p15`), `prot_lfq` (Cox), `prot_lfq_fragpipe` (IonStar), `prot_tmt` (TMT `R0`), `tmt_tech` (declared; item 36), `trx_screen` (airway, Quartet RNA, SEQC, Schurch), `metab_lc` (T-L4, designs A and B), `lipid_canonical` (ST002402, N1 and N2). Sets, units and options: the tickets KIT-296 to KIT-299 as revised 2026-12-03.
- Options per route: legacy Automatic, legacy Manual, `groups_all_features`, `technical_replicates` (where a replicate design is declared), `supplied_controls` (where the tickets allow: not on `quartet_*` and `schurch_*`, item 37), `first_pass_nulls`, `none`; limpa: covariates and correction modes. The shipped default is read from the recorded options, never run separately (items 29).
- Seeds, contrasts, the pre-RUV states and the identity rules: the freeze records of KIT-160 to KIT-166 and KIT-168, `inputs.tsv`, `step-p-pins.tsv`, items 23 and 32.

## 3. Runner rules (declaration-inputs.md items 1 to 42)

Guard (15); analysis record and its size rule (22); identity (23, 32); induced failure and induced refusal (24); status of a refused cell (25, 27, 28); message patterns (33, rechecked against KIT-308); da-counts (42); download rule (6); sizing with a 260-minute timeout (7, D-05); console and messages (5, 10); data licences (11 to 14; VAL-47, VAL-467).

## 4. Facts declared with their labels

- F1, KIT-162: UPS entries from the fallback build, F1 not recorded (35). F-T: desk read holds; `tmt_tech` declared (36). F-S passed and F1 of KIT-163 answered (37). G-M2b: no reference batch named (39); G-M2a: inferred (39). G-L8: Supplementary Data 7 areas (41). The 11 supplied metabolomics controls: where they drop out, `<from the redo's controls-dropout.tsv>` (38).

## 5. Requests and spend

`spend-restatement-method.md` (D-05); the table `spend-restated-redo.tsv` is filled in after the redo: `<requests, sets, planned minutes and core-hours>`.

## 5b. Per-set plan (Declaration read 2, item 4)

`set-plans.tsv` (committed with this draft): one row per set with the route and option class, nuisance columns and types, replicate groups, the run-rank derivation, frames, truth adapters, flags, seeds and exemplar candidates, from the tickets and the preparations. Open before the freeze: the PXD055981 run-rank derivation (verify against KIT-160's design, record), IonStar's run order (read `experiment_annotation.tsv` raw-file names; else none), the per-set contrast-label map (from `contrast-labels.tsv` of the redo, names only), the exemplar rule applied by the scorer.

## 6. Predictions

Committed with this declaration: the counted-run predictions drawn from the redo (D-06; skeleton in `predictions.md`, "Declaration preparation"): `<per route, set and option: outcome class, k, identity, supplied-list check, analysis record, wall time>`.

## 7. Open before the freeze

D-01 (scorer, separate agent), the new release commit, the redo and its record, D-05 and D-06 filled in, Declaration read 2 (auditor).

## 5c. SEQC exemplar labels (DRAFT for the coordinator's review, 9.4 item 16; not frozen)

The transcriptomics exemplar by the frozen rule (9.2 item 4) is a SEQC site (the sets that run the full option list: `supplied_controls` enters because F-S passed, and only the SEQC sites run it); the alphabetically first site among equal sample counts. Draft labels for its e and f cells: **e (truth accuracy on the ERCC truth)**: "ERCC spike-ins, A against B: FDP and TPR over the changed and the unchanged (ratio-1) spike-in ids the option tested; the TPR denominator is the spike-ins the `none` option tested"; **f (reference agreement)**: "TaqMan qPCR, A against B: fold-change error only (the RMSD of the centred fold changes over the genes the option tested that carry a qPCR value; the offset is reported); not a call-based measure: no FDP, no TPR"; both cells state "used to estimate W: few calls by construction" for `supplied_controls`, and the SEQC supplied-controls band carries the near-oracle mark ‡ (the controls are the ratio-1 ERCC spike-ins, which are the ERCC truth's own null class: P2-13; 9.4 item 17 lists SEQC beside PXD055981, Cox, IonStar and TMT), and the Quartet `quartet_bal` set appears as the grey context set with its PVCA label "two-level group, weakly estimated". Whether `quartet_bal` or the SEQC site is drawn as the exemplar follows the rule's output, read from `exemplar.tsv` of the counted scoring, not from this draft.


## 5d. Corrections made at the first real call, before any counted run (Declaration read 3 part 2 audits them)

1. **KIT-160 `readSheetAmounts` (ledger VAL-543).** The frozen preparation read the amounts block J49:N60 of the deposited design sheet as five numeric columns; the deposit holds the mix label in J ("H1E-B") and the four amounts K562, E. coli, HeLa and yeast in K to N, with no ratio column. The reader now takes the label from J, the amounts from K to N, computes the ratio as yeast / E. coli and matches rows to the mixes by label (hyphen to underscore). The section 5.3.1 and lifecycle assertions are unchanged. `kit-160/prepare.R` sha256 before `837a2cb996a4c0b897aceb9dcf15d355ce2cdd7cdc5158dc2fcc3921f27b8d5f` (d9ddb6ee2), after `9bcb765faa6e9fba10942e4001ec5b208df9931e5a0d26f54f3edf7b5bf2e580`. The five reference ratios the ticket prints equal yeast / E. coli of the deposited amounts (a desk read of the cached design-sheet values, design amounts and no run data): H1E-B 0.4862987192, H1E-C 1.6938110015, H1E-D 3.3722905827, H1E-E 4.9673512121, H4E-E 4.9094993 (the ticket's 4.9095 to 1e-4). No declared value changes.
2. **p15 primary-group names.** The config declared the primary as `E` against `C`; the deposited group names are `H1E_E` and `H1E_C` (the lifecycle unit `lc-full` has H1E_F, H2E_A, H2E_E, H3E_E with primary H1E_F against H2E_E). ONLY THE GROUP NAMES changed: the declared mixes E and C did not.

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

## 5f. Counted-run preparation (committed, NOT pushed; the freeze and the send wait for the audit verdict and the coordinator's word)

`counted-plan.tsv` (one row per script of a request: units, options, variants, designs, the reference lifecycle and the planned minutes), `spend-restated-redo.tsv` (D-05), `counted-predictions.tsv` (D-06, from the redo's lifecycle facts only), `counted-requests/*.json` (nine requests, `K295_SCORER=score`, the package commit is a placeholder until the freeze) and the generator `make-counted-requests.py`; the per-unit driver `counted.R` is generated from `lifecycle.R` by `make-counted.py` (a counted unit has no alone, induced-failure, induced-refusal or trace cell; the ticket is fetched and prepared once per script; N2 and design B cells are built from the declared tokens; SEQC supplied controls are the ratio-1 ERCC subgroup of the pinned ExFold table intersected with the unit's pre-RUV features; the Quartet and Schurch sets run without `supplied_controls`, F1 of KIT-163 answered: no ERCC rows).

### 5g Job-log disclosure (Declaration read 3, P2-09)

Logs of the nine-lifecycle redo contained call-count lines; not read by anyone. Counts of matching lines over the 25 redo run logs (counted with `grep -c` on the downloaded log archives; no line shown or read): narrow pattern (`significant (genes|proteins|metabolites|lipids|features)`, `Glimma: Highlighting`, `differentially (expressed|abundant)`) = 0 lines; full masking pattern (`significant|glimma|highlight|differentially|[( ]up[, ].*down|[0-9] up\b`, case-insensitive) = 135 lines (5 in each of 23 runs, 10 in each of 2). Whether those lines carry call counts is not known and will not be checked. The first dress rehearsal never started (dispatcher rejected upper-case request names), so it produced no logs. From the next rehearsal on, `k295MaskLines` masks all digits on any re-printed app line matching the full pattern.

## 5h. Declaration read 3 part 2: text items and fixes (P2-01 to P2-16; written 2026-12-03; DRAFT until the freeze)

**Bound commit and pins.** Bound release commit (the commit the counted runs bind to, item 16): `5319416e` (staging v0.9-staging, release candidate; `2fe37708` was the earlier candidate and is superseded). Run branch `k295-redo-run`; the rehearsal ran on `c35661f2f58b57c03137f26c2581eba785ce6e86` (docs/qa only above the bound commit). The counted run branch commit is written at the freeze. Scorer pin: branch `kit-295-scorer` at `a3bc422d5` (59 tests) merged into `kit-295`, plus the scorer-side changes below (61 tests, 0 failed). Runner pins (sha256, first 16 hex, at kit-295 commit `82d6fcdcd`): plan-writer.R 107b312b9108e8e0; lifecycle.R 6c65b39e4164cdd5; k295-cell.R 1fc626d625ab3f1a; score-job.R b61e5d4424614c00; counted.R 82f28fce4bc72c2a; plan-config.tsv 14514688403169a6; make-counted-requests.py 4696cfad4a2273e7; scorer-cell.R 6135110a74fb1cda; scorer-lib.R 15916f419844af69; scorer-set.R 83729a366b69c9f0. Full sha256 values are recomputed and written into `step-p-pins.tsv` at the freeze.

**Scorer-side changes (listed for Declaration read 4; made on `kit-295` only, `kit-295-scorer` untouched):** (1) `scorer/scorer-lib.R:619`: `n_unmapped` in `scTruthAccuracy` adds the tested rows whose key starts `unmapped:` (the runner's key remap marks a feature with no unique truth key that way, and the adapter is then `identity` and counts 0). (2) `scorer/scorer-cell.R:26`: the `n_unmapped_keys` attribute adds the same count (finite p, key starts `unmapped:`). (3) `scorer/scorer-cell.R:342`: the true-null share's status reads "the reference defines no complete null class (n tested features have no unique truth key)" with n. (4) `scorer/scorer-cell.R:345-346`: the feature-resampling interval is written for TPR in modes `quartet_rna` and `tl4` too, for FDP only in `standard`. Known-answer tests: `scorer/tests/test-scorer-cell.R` (two tests added); the scorer's own set: 61 tests, 0 failed.

**P2-06 (a) Features without a unique truth key (the ambiguous-key exclusion).** The rule is KIT-160 5.3.4 (an app protein group that maps to more than one `Protein.Group`, including groups the package merged, is `ambiguous`; one with no group is `unmapped`); 6.4.1 takes keys, classes and universe from the cited ticket. Such features are tested and called but not scored against the truth (5e). In the redo's `none` cell, DIA excluded 446 of 5,114 tested ids (8.7 %) and limpa 635 of 6,411 (9.9 %); FDP, TPR (denominator: the ok-keyed positives that `none` tested) and the fold-change error are over the uniquely keyed features only. **Caption for F-J and F-K: "DIA and limpa are scored on different feature universes."**

**P2-06 (b) Item 24, the induced refusal, per family.** Lipidomics: two real identifiers from one assay give the per-assay refusal. Metabolomics: two absent identifiers (two real identifiers are a valid list since KIT-307, the kernel accepts them with k 0, kept on record as an unfavourable instrument result). Both refusals have class `omics_ruv_controls_unmatched`. The kernel's own k refusals (`omics_ruv_factors_refused`, `ruv_k_not_estimated`) are NOT induced on real data; they were shown on the fixture only (LC-02): a stated limit. The naturally occurring refusal `omics_ruv_insufficient_controls` (metabolomics `legacy_manual`) is observed. The induced refusal is a lifecycle cell; the counted runs have none.

**P2-06 (c) Item 38, the T-L4 supplied controls.** The 11 spiked standards of the T-L4 design meet the shipped intensity filter at the step `metab_intensity_filtered` (R/func_metab_qc_filtering_helpers.R:17-67, `omicsIntensityFilterKeep` R/utils_workflow_omics_declarations.R:369); 7 are removed before RUV (the names are those of the ticket's public table: ledger VAL-541). The 4 that survive are cholic acid, deoxycholic acid, ursodeoxycholic acid and indoleacetic acid (three bile acids and one indole). The supplied cell uses those 4 and completes with k 0, which is equivalent to RUV off. Limit: the T-L4 `supplied_controls` result says nothing about KIT-166's 11-standard design. Quirk row Q-metab-005 (category default, severity needs_workaround, candidate action owner_decision or help_text).

**P2-06 (d) IonStar run order.** KIT-161's preparation carries the raw-file column as `raw_file` and states that acquisition order is not decided (kit-161/prepare.R:231). The raw-file names have not been read for an order and none is assumed: `ion1` runs with no recorded nuisance factor (`plan-config.tsv` row `^ion1`, nuisance_cols empty); W-based options read their W only as a design-matrix output. If the names show an order later, it is a new declaration before any use.

**P2-14 sizing and limits.** Real limits: 280 minutes per script (workflow maximum), 360 minutes per job (GitHub); the 260 of the earlier text is superseded. Basis: the redo-measured minutes per request (`counted-plan.tsv`, from `redo-journey.tsv` f and cell seconds); each script's timeout is 140 percent of its planned minutes plus 10, capped at 280, and the score job's is 30; with about 15 minutes of set-up every request totals at most 325 minutes (R9). Splits along pair and level boundaries: R5 into `r5a` (airway, SEQC) and `r5b` (Schurch: full and ten draws together); R6 into `r6a` (A15 and the C levels, designs A and B) and `r6b` (the H half-units: ten `split:H` groups). Eleven requests, planned 81.7 core-h by `spend-restated-redo.tsv`.

**P2-02, P2-03 and P2-16 plan flags.** `pair_rule = level` for `^C[0-9]+_[0-9]+$` (T-L4 C0 and C2 separately, 45 pairs each). `bootstrap` (feature resampling, 6.4 (ii)) TRUE for `qbal`, `schurch-full` and `A15` (and the non-counted Z168, Z156) and FALSE for SEQC (multi-unit, across sites: no feature resampling declared), the Schurch draws, Quartet pairs and batches, the C and H units; the TPR interval is also written in `quartet_rna` and `tl4` modes.

**P2-11 and P2-12 SEQC.** The supplied cell at a SEQC site runs only if at least 20 of the 23 ratio-1 ERCC ids remain after the route's expression filter; otherwise the site reports "not applicable: n < 20 ratio-1 ERCC after the expression filter" with its n. The ERCC truth is the A against B contrast only (the contrast the ratio-1 subgroup and the expected ratios are declared for).

**P2-07 the rehearsal (sealed-score).** Every measure is computed in a private folder of the job; only these leave it: `sealed-counts.tsv` (metric rows per measure and status), `sealed-totals.tsv`, `sealed-files.tsv` (row counts of the set-level files), `set-unpaired.tsv`, `pairing-check.tsv`, `plan-columns.tsv`, the names, controls and plan checks. `metrics.tsv`, `da-counts.tsv` and the set-level value tables stay private and are not exported. App log lines that match the full masking pattern have their digits masked (5g). Predictions: `predictions.md`, section "Declaration read 3, part 2: the fixes and the sealed-score rehearsal". Spend: redo 64.40 core-h of 75; this rehearsal ceiling 110 core-h (raised under VAL-537 before the send; planned 81.7).

**P2-08.** Pairing known-answer test (run 47069254899, 2026-12-03): PASS, 34 pure tests and 20 pairing expectations, 0 failed, about 0.8 core-h.
