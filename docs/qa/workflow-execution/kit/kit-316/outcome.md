# KIT-316 outcome (in progress)

Branch `kit-316` on 91d97960 (KIT-314 Part A head). Ticket r1.2, sha256 `7a2372f7...dc02`.

## Parked, and why (coordinator, 2026-12-04: nothing is merged into kit-316 until it lands on v0.9-staging)

| Item | Waits for | Reason |
|---|---|---|
| D6 (the estimated factors) | KIT-313 on staging | it calls `ruvFactorDesignCorrelation` and `ruvDesignCorrelationReference`, which exist only on branch kit-313 |
| T12 (shipped gates in all four omics), the lipid/metab half of T9 | KIT-315 on staging | on this base the section is shown for proteomics and transcriptomics only |
| T9 fixture "a control list held pre-selects `supplied_controls`" | the KIT-312 correction pass on staging | the pre-selection is that pass's code |
| D1's cost clause and D7 for `batch_in_model` and `groups_all_features_batch` | KIT-314 Part B | the options do not exist yet |
| Simulator lifecycle and pilot, `predictions.md` section 5, arms 61 to 65 | KIT-314 Part C (cells and seed table) and KIT-313's run copies | ticket 5.1: the predictions are frozen only after both tables are committed; no request before the freeze |
| Public lifecycle and public stage | the coordinator's ledger row extending VAL-557 | ticket 5.1 |
| P-R13 outcome | the public stage (IonStar) | OQ-11 is closed by ledger row VAL-563 (owner, 2026-12-04): "supported on this set" only if all three contrasts lead both by the count and by the share above an overlap of 5 among features with a missing value; "consistent with, not separated from the amount of missing values" if they lead by the count only; "not shown" otherwise. The rule is the one ticket 5.6 already tabulates, so no code or prediction changes; the ticket file (hash-pinned) is not edited, its "pending owner" on that row is read as closed. No outcome exists until the public stage is run |

## Engineering decisions (recorded here; the coordinator's to confirm)

1. **Automatic deadline inside the compute.** The registry's `worker_deadline` belongs to an operation name and has a floor of 60 s, and the in-process route has no worker deadline. The 300 s limit of the automatic shuffle request is therefore enforced inside `computeRuvDiagnostics` (`ruvDiagWithDeadline`; option `MultiScholaR.ruv_diagnostics_deadline`), the same on both routes; a request by the analyst runs without it under the policy deadline.
2. **Seed constant of this ticket**: `RUV_DIAGNOSTICS_LABEL_SEED` = 20261205 (rule L case iv; the split of the controls in D8).
3. **Rule L, case (iv)**: the observed arrangement is counted with the 999 drawn ones (1,000 values), as it is among the enumerated ones in case (iii).
4. **Rule L, the distinct number** is the labelled number divided by the number of renamings that exchange labels with equal counts in every stratum (exact; 3 against 3 gives 10, 4 against 4 gives 35, 6 against 6 gives 462, the S8 layout 225).
5. **D2's set level and the features it is drawn on.** Ticket 3.7 prices the set level as refits of the features measured in every sample. The share of features above their own 95 % point is therefore recorded twice: over every feature that can be read (`share_above`, the number of the draft sentence) and over the features measured in every sample (`share_above_complete`), and the rearranged-label level belongs to the second. See open question 1.
6. **`estimateRuvFactorCount`** gains `additional_term` only; the removed model is built by the new helper `ruvFactorCountModel` (the same expression as before when the argument is NULL). `removed` reads "groups and the additional term" when the argument is given. No new field is returned.
7. **Diagnostic scale for lipidomics and metabolomics** repeats the panel's log2 rule (`omicsLog2SampleColumns`) on a matrix; scale ids `log2_median`, `raw_log2_median`, `tmm_log_cpm`, version "1".
8. **T6's "exactly one arrangement is strictly above the level"** is asserted on rule L itself with a continuous statistic (35 distinct values); D5's own statistic is a share of a few controls and has ties, so for D5 the test asserts the level against the 34th of the 35 hand-computed shares.

9. **D7, "can no longer be compared".** Counted from an own check per pattern of measured samples (the comparison's weights against the row space of the model on those samples), because limma keeps the comparison when a factor is aliased with it on a feature's samples. A feature is "tested" for a pair in a fit when the pair can be estimated on its samples and a residual degree of freedom is left; `lost` counts the features tested without the terms and not with them, whichever of the two reasons applies.
10. **D7, terms that add nothing.** Columns of the terms that add no rank to the groups on all samples are left out before the fits (one indicator of a batch; a term equal to the groups gives the status `terms_add_nothing`).
11. **D7's overlap reference** is drawn here (`ruvDiagOverlapReference`): the same 2,000 draws as KIT-313's reference (seed 20261204, the same RNG kinds, `length(group) * q` standard normal numbers per draw), read as the overlap term per pair, 95th percentile by `quantile(type = 7)`. KIT-313's function returns a correlation, not an overlap, and is not on this base.
12. **D7's fold-change amount** is the constant `RUV_DIAGNOSTICS_FOLD_CHANGE` = 1 (draft; the owner's).
13. **D8, what "from one half" means.** RUV-III reads every feature of the matrix it is given (the directions come from all features, the factors from the controls), so the held-out half is removed from the matrix of the estimate, not only from the control list. The kernel is passed to `ruvDiagD8` as a function of (controls, excluded features), one per route.
14. **D8's statuses**: `no_list`, `no_factor` (k = 0), `outside_validated_size` (`too_few_controls` below 50 controls measured in every sample, `k_above_limit` above 5), `not_computable` (the kernel refused a half).

15. **Product and record section.** `buildRuvDiagnosticsProduct` returns one product per request (stage and part) for every assay; `ruvDiagnosticsRecordSection` turns it into plain lists (data frames as columns, matrices as rows, named vectors as named lists) and leaves the sample-level plot values (D4's scores and labels) and the estimate's shuffle-by-pattern matrix in the product.
16. **After a run** D2 to D5 are computed on the matrix that entered the RUV step as it is (scale name `as_normalised`), so that D3 reads the run's own saved estimate; only the before stage is put on the diagnostic scale.
17. **D7's shuffled-data noise value** is read from the run's saved estimate (`ruvDiagShuffledNoise`), so the cheap request needs no shuffle.
18. **Sentences.** One function, `ruvDiagnosticSentences`; every word from a `diag_` entry of `omicGuiRuvTexts`, every number through `formatRuvDiagnosticNumber`. D4 has no sentence of its own when D3 has no values. D5 names the group in which the controls are lower, so "lower" never changes with the sign.
19. **Plots** are drawn from the saved values alone (`plotRuvDiagnostic`); D7's axis is log2 with the labels in ratio units and the line at 1; D2's chance law is drawn as the count expected per bin.
20. **Section**: one output per assay row (`ruv_diag_assay<n>`), one plot per diagnostic and row (`ruv_diag_<id>_assay<n>`), D4's colour choice `ruv_diag_d4_colour`, the control `ruv_diag_compute`.

## Deviations from the ticket's text (for the coordinator)

1. T9 lists "choose" and "best" among the words no diagnostics text may hold, and the ticket's own head sentence (3.6) holds both. The test covers every `diag_` entry except `diag_head`, which is kept as the ticket gives it.
2. T9 lists "larger", and the ticket's D3 rule sentence reads "every larger pattern was counted". The draft here reads "every pattern before it was counted", so the test stays strict. The owner's to change.
3. D2's share sentence follows open question 1 (the like-for-like pair first, the share over all readable features as a number without a level).
4. D1's cost sentence (the batch in the statistical model) is not written: the options it describes are KIT-314 Part B (parked). D1 shows the table, the comparisons that can be separated and the sentence for those that cannot.

## Open questions for the coordinator

1. D2, the share's level (statistics; recommendation attached). The draft sentence prints the share over all readable features beside a level drawn on the features measured in every sample. Recommendation: the sentence prints the share on the features measured in every sample beside its level, and the share over all readable features as a separate number without a level. A1 judges the like-for-like pair. Drawing the level on features with missing values would cost one decomposition per missingness pattern per arrangement.
2. The six script facts of inventory (f) that differ from the ticket's text.
3. P-R13, the denominator of the share (statistics; recommendation attached; needed only at the public stage). Ticket 5.5 reports per contrast "the number of features with at least one missing value" and the share of them above an overlap of 5, to separate the mechanism from the amount of missing values in group C. Counted over any sample, that number differs between contrasts only through comparability, so it cannot show that group C has more missing values. D7 therefore records both: `with_missing` (a missing value in any sample) and `pair_missing` (a missing value among the samples of the contrast's two groups), each with its count above 5. Recommendation: P-R13's share and its "lead by the share" use `pair_missing`; the reading's count stays as written (any sample). To be fixed in `predictions.md` before the public request.

## Draft strings for the owner (VAL-560 F)

Every entry of `omicGuiRuvTexts` whose name starts with `diag_` (91 entries, `R/utils_omic_gui_config.R`) is a draft for the owner: the headings, the captions of the two stages, the rule L sentences, one or more sentences per diagnostic and status, the plot axis titles and the D1 table heading. The table with one row per entry is written when the routes are in (their statuses add no further text).
