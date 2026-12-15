# KIT-295 restart: rules added after the look (2026-12-15)

**Status.** Every rule here was written **after the look**. Both counted runs of the stage, 0.9.1 (VAL-549) and 0.9.2 (VAL-692, VAL-704, VAL-706), and the figure-code proof on the 0.9.2 aggregates (branch `kit-295-t2`, VAL-963) had been seen before any of them was written.

**Scope.** These rules apply to the stage's third counted run and to its figures F-J and F-K. They are pinned by sha256 in that run's declaration.

**What they cannot change.** No rule here changes a measure's definition in KIT-295 section 6 or any rule frozen in a benchmark ticket's `frozen-rules.md`.

**Authority.**
- The coordinator's rulings of 2026-12-15 on the restart plan's findings 1 to 5 (`tickets/kit/PLAN-kit295-restart-20261215.md` section 8).
- The ledger rows VAL-963 to VAL-967.

## R1. PCA sample scores (panel a)

**What the third run exports.** For each exemplar, and for the options `none` and `groups_all_features`, the run exports the PCA sample scores defined in KIT-295 section 6.2, item 1. These are scores computed on the retained samples and the common features.

The export carries these fields:
- `set`
- `unit`
- `option`
- `sample`
- `group`
- `PC1` and `PC2` (in the units of the data)
- the variance share of PC1 and of PC2
- `n_samples_retained`
- `n_common_features`

**Which unit.** For a multi-unit exemplar, the unit is the one with the lowest seed (section 9.2, item 5).

**Licence.** These are sample-level aggregates, not feature-level tables, so they may leave the job (VAL-47).

**How panel a is drawn.** Panel a is drawn from this export by section 9.3. A preset that is refused gets the section 9.3 text "refused: [class]".

## R2. Refused runs

**What the report lists.** The third run's report lists every planned cell that did not complete. Each row carries:
- `run`
- `set`
- `unit`
- `option`
- `outcome`, which is `refused`, `failed` or `reset`
- the condition class
- the reason class
- for `failed` only, the masked message sha256 (KIT-295 section 5)

**How the figure shows them.** Panel b draws each such cell with the glyph of section 9.4, item 19: a saltire for refused, an open triangle for failed. A cell that is absent from both the completed rows and this list is "not in the plan for that set" (blank). A refusal is never drawn as a zero.

## R3. The two batch options (`batch_in_model`, `groups_all_features_batch`)

**Not drawn in F-J or F-K.**

**Reason, read from the code at `origin/staging-merge-20261214e`.** The shipped app does not offer these options:
- `omicGuiRuvBatchOptionsEnabled()` is TRUE only when `options(MultiScholaR.ruv_design_panel)` is explicitly TRUE (`R/utils_omic_gui_config.R:1385-1392`).
- That option is set only by the test setting `MULTISCHOLAR_TEST_FEATURES=1` (`packaging/electron/entry.R`).
- `omicNormRuvMarkBatchOptions()` drops both options otherwise (`R/mod_omic_norm_panels.R:953-957`).
- They are still gated as "until the simulator's decision table is read" (KIT-314, VAL-560 B).

**What is kept.** Their 0.9.2 cells stay in the 0.9.2 record. If the third run produces any such cells, they are reported in the supplement, labelled "test setting only; not offered in the shipped app".

**If they ship.** If a later decision ships them before the third run's freeze, this rule is revisited before that freeze, not after it.

## R4. The transcriptomics exemplar

**The rule stands as written.** The written rule is section 9.2, item 4 of KIT-295, r1.8 and r1.9, written 2026-12-01, before any counted run. It reads:
- the exemplar is the set with the most samples among the sets that run the full option list;
- the full option list includes `supplied_controls` when a set passes its ERCC gate;
- in that case, "the rule then picks the largest set that runs it".

**Before 0.9.2: `quartet_bal`.**
- The 0.9.1 declaration (kit-295 `759d4abd5`, section 5c, D4-06) made `quartet_bal` the exemplar.
- The reason: the SEQC ERCC gate failed (16 to 18 ratio-1 ERCC identifiers per site, against the declared 20), so no set ran `supplied_controls`.
- That was the rule applied to the gate outcome. It was not a separate choice.

**Since 0.9.2: `seqc`.**
- The ERCC controls are exempt from the expression filter (VAL-547), so SEQC runs `supplied_controls`.
- Under the written rule the exemplar is therefore a SEQC site: the alphabetically first among equal sample counts (16 each).
- The 0.9.2 report's `exemplar.tsv` in `k317-r5a-trx-airway-seqc` names `seqc`.

**The R-10 edit is not a rule.** R-10 in `results-092/EDITS.tsv` replaced the void `quartet_pairs` row of the r4a band with `quartet_bal`. That edit was made after the 0.9.2 look and is recorded here as after the look.

**For the third run.** The exemplar is decided by the written rule from the declared option list (section 9.2, item 4): `seqc` if SEQC's supplied controls are declared applicable. The panel e and f labels follow section 9.4, item 16 for a SEQC exemplar. Those labels are drafted in the third run's declaration before the run.

## R5. F-K fold-change error axis, and the SEQC frame

**Axis.**
- The F-K error column uses one linear log2 axis per block row, symmetric about 0.
- The half-range is the smallest of 0.5, 1, 2 or 5 log2 units that contains every bias mark and every RMSE tick in that block row.
- A mark beyond 5 is pinned at the limit with the "//" glyph (section 9.4, item 13).
- This is the ladder the figure-code proof used, now declared, after the look.

**SEQC frame.**
- SEQC's qPCR error is drawn in KIT-163's centred frame, as section 6.4.1 says: each feature's error minus the set's centring offset.
- The offset is reported beside the cell.
- The centred bias and the centred RMSE are computed by the scorer from feature-level errors inside the job, and exported as their own measures.
- They are not derived afterwards from the uncentred aggregates.
- The uncentred values stay in the table twin, labelled.
