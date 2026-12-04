# KIT-315 dependents run 47377985059 (base 7eac7f07, head 2a0097be): classification of the 8 files with new failures

Classes: (a) expected by the ticket (old per-omic gate, Skip/three-mode or "recommended" expectations that VAL-561 and r1.2 supersede): the test expectation is updated; (b) stored-reference drift (VAL-410 re-record): recorded, not changed; (c) product defect: fixed in R/.

| File / test | Class | Reason |
|---|---|---|
| kit294 T1 (`norm-ruv_mode` default `automatic`) | (a) | With the panel on, the authoritative pre-selection is the design radio `norm-ruv_design` = `none` (the Skip entry). `omicNormRuvDesignChoice` maps `none` for lipidomics/metabolomics to `legacy = TRUE, skip = TRUE` and `omicNormApplyRuvDesign` then sets `ruv_mode` and `ruv_parameters$ruv_mode` to `"skip"` whatever the legacy radio holds. The legacy radio sits in a conditionalPanel shown only when `ruv_design` is a legacy design, so `automatic` reaches a run only when the user chooses `legacy` (T4a/T4d assert Skip after Automatic, same run). Not a defect. Test now asserts `norm-ruv_design == "none"` with the panel on and `skip` with the option FALSE. |
| kit294 T4 (`value="skip"` radio) | (a) | The legacy radio under the panel offers Automatic and Manual only (single Skip entry, ticket 1.3); the skip conditionalPanel markup stays. Test asserts that, and today's tab (option FALSE) keeps the Skip radio. |
| kit304 T1c, T2, T4a (lipid/metab gate off, `norm-ruv_mode` skip, no design section, no DA node, choice NULL) | (a) | Old per-omic gate expectations; replaced by the VAL-561 ones, with the option-FALSE cases kept. |
| kit305 T9 (second `[error 5] Error:` notice, lipidomics managed tab) | (c) | Product consequence of opening the panel: `failed` in `R/mod_omic_norm.R` adds its own "Error:" notice whenever the gate is on, so a stopped lipid/metab RUV run showed two notices (the step's, KIT-305, and the tab's). Fixed: for lipidomics/metabolomics the tab adds its notice only where it adds the control-list hint. Transcriptomics and proteomics unchanged. |
| module-ci-trx-norm MCI-030.4 | (a) | Not a trx change. The failing expectation is the test's lipid side (`expect_match(lipid, 'value="skip"')`, "the lipid tab is unchanged"); the lipid tab now has the design radio. Updated; trx assertions pass on head. |
| omic-norm-ruv-design (26 expectations: tables' `selected`, per-omic gate, gate-off server, "Recommended" label text, row HTML, technical-replicate selection, NULL-omic choice and DA lines, summary with gate off) | (a) | Old per-omic gate, `selected` = `groups_all_features`/`technical_replicates`, badge label and NULL-omic ("no omic = option alone, default off") expectations; each updated or pinned to option FALSE. |
| residency lipid and metab (`lipid_ruv_corrected` absent, `lipid_normalized` instead) | fixture artefact, (a) | The step is the normalisation tab's RUV run. The helper sets only the hidden legacy radio (`norm-ruv_mode = "automatic"`) after the UI defaults, which now include `ruv_design = none`; the product (correctly) runs Skip. A user cannot reach that hidden radio without choosing `legacy`. The helper now also sets `norm-ruv_design = "legacy"`. |
| omic-norm-module scenarios (run state `lipid_ruv_corrected` missing, F105-02 history) | fixture artefact, (a) | Same mechanism: the scenario driver sets `ruv_mode` manual/automatic with the default `ruv_design = none`; `run()` now chooses `legacy` with the mode where the design default is `none`. |
| omic-norm-module (a) UI html/ids, outputs/provenance digests | (b) | Stored references: norm UI parts, capture digests (these were already failing on base, VAL-470 class). Not changed. |
| omic-da-module (a) DA UI parts and (b) captures | (b) | The DA UI gains the `ruv_association_warning` output (K315 ticket section 7). Frozen UI id lists/digests (also already failing on base). Not changed. |

## Re-run 47400556961 (21 files, head 059465cb, base 7eac7f07): result rows

| File | Result | Class |
|---|---|---|
| test-kit294-lipid-metab-ruv-default.R, test-kit304-prot-ruv-default.R, test-omic-norm-ruv-design.R | ok (count-changed only) | (a) done |
| test-module-ci-trx-norm.R (MCI-030.4) | back to its base failure | (a) done |
| test-workflow-omics-residency.R, test-kit305-ruv-failed-run-stops.R | out of the failing list | fixture artefact and (c) fixed |
| test-omic-da-module.R | still failing like base; the head differs from base only in the output-id list (`ruv_association_warning` added) | (b) VAL-410 |
| test-omic-norm-module.R | still failing like base; head differs from base only in the `outputs` field | (b) VAL-410 |

Condition for accepting (b) on the norm-module scenarios: which fields differ between base (7eac7f07) and head, read from the run's compare-failures (no stored reference changed). All eight Skip, manual and automatic scenario captures (lipid and metab) give, per field, base actual against head actual:

| Field (digest) | Skip scenarios (run, reset, correlation, final_plot, export; both omics) | Manual and automatic scenarios (run, skip_correlation, reset) |
|---|---|---|
| `provenance` (the run provenance: operations, parameters, values, identities) | identical on base and head (e.g. lipid run 1c4d02c3, reset 500c67aa, correlation/export/final_plot ba45865b; metab run b83aa045, reset 898330c8, others acf4a0c1) | identical |
| `states` (state digests) | identical | identical |
| `outputs` (the rendered output values of the tab: `ruv_design_summary`, the control list read-only and count slots, the design section's outputs) | differ on head (output set gained) | differ on head |

So the Skip request, run provenance and states are unchanged by KIT-315; the only digest that moves is the tab's output set. The provenance and state digests already differ from the frozen references on base (earlier drift), unchanged by KIT-315.
