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

The transcriptomics exemplar by the frozen rule (9.2 item 4) is a SEQC site (the sets that run the full option list: `supplied_controls` enters because F-S passed, and only the SEQC sites run it); the alphabetically first site among equal sample counts. Draft labels for its e and f cells: **e (truth accuracy on the ERCC truth)**: "ERCC spike-ins, A against B: FDP and TPR over the changed and the unchanged (ratio-1) spike-in ids the option tested; the TPR denominator is the spike-ins the `none` option tested"; **f (reference agreement)**: "TaqMan qPCR, A against B: fold-change error only (the RMSD of the centred fold changes over the genes the option tested that carry a qPCR value; the offset is reported); not a call-based measure: no FDP, no TPR"; both cells state "used to estimate W: few calls by construction" for `supplied_controls`, and the Quartet `quartet_bal` set appears as the grey context set with its PVCA label "two-level group, weakly estimated". Whether `quartet_bal` or the SEQC site is drawn as the exemplar follows the rule's output, read from `exemplar.tsv` of the counted scoring, not from this draft.
