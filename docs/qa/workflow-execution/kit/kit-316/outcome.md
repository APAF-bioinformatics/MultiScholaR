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
| P-R13 outcome | OQ-11 in the ledger | the implementation reports all three outcomes; none is recorded yet |

## Engineering decisions (recorded here; the coordinator's to confirm)

1. **Automatic deadline inside the compute.** The registry's `worker_deadline` belongs to an operation name and has a floor of 60 s, and the in-process route has no worker deadline. The 300 s limit of the automatic shuffle request is therefore enforced inside `computeRuvDiagnostics` (`ruvDiagWithDeadline`; option `MultiScholaR.ruv_diagnostics_deadline`), the same on both routes; a request by the analyst runs without it under the policy deadline.
2. **Seed constant of this ticket**: `RUV_DIAGNOSTICS_LABEL_SEED` = 20261205 (rule L case iv; the split of the controls in D8).
3. **Rule L, case (iv)**: the observed arrangement is counted with the 999 drawn ones (1,000 values), as it is among the enumerated ones in case (iii).
4. **Rule L, the distinct number** is the labelled number divided by the number of renamings that exchange labels with equal counts in every stratum (exact; 3 against 3 gives 10, 4 against 4 gives 35, 6 against 6 gives 462, the S8 layout 225).
5. **D2's set level and the features it is drawn on.** Ticket 3.7 prices the set level as refits of the features measured in every sample. The share of features above their own 95 % point is therefore recorded twice: over every feature that can be read (`share_above`, the number of the draft sentence) and over the features measured in every sample (`share_above_complete`), and the rearranged-label level belongs to the second. See open question 1.
6. **`estimateRuvFactorCount`** gains `additional_term` only; the removed model is built by the new helper `ruvFactorCountModel` (the same expression as before when the argument is NULL). `removed` reads "groups and the additional term" when the argument is given. No new field is returned.
7. **Diagnostic scale for lipidomics and metabolomics** repeats the panel's log2 rule (`omicsLog2SampleColumns`) on a matrix; scale ids `log2_median`, `raw_log2_median`, `tmm_log_cpm`, version "1".
8. **T6's "exactly one arrangement is strictly above the level"** is asserted on rule L itself with a continuous statistic (35 distinct values); D5's own statistic is a share of a few controls and has ties, so for D5 the test asserts the level against the 34th of the 35 hand-computed shares.

## Open questions for the coordinator

1. D2, the share's level (statistics; recommendation attached). The draft sentence prints the share over all readable features beside a level drawn on the features measured in every sample. Recommendation: the sentence prints the share on the features measured in every sample beside its level, and the share over all readable features as a separate number without a level. A1 judges the like-for-like pair. Drawing the level on features with missing values would cost one decomposition per missingness pattern per arrangement.
2. The six script facts of inventory (f) that differ from the ticket's text.

## Draft strings for the owner (VAL-560 F)

None yet: sequence A's statistics carry no user-facing text. The table starts with the panel.
