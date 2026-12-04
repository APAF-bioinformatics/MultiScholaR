# KIT-315 repair pass after AUDIT-KIT-315-impl-20261205 (budget decision: up to 40 core-h)

## Findings closure

| ID | Action | Where |
|---|---|---|
| F-01 | The export records the run's effective mode: `omicNormEffectiveRuvMode` reuses `omicNormRuvDesignChoice` and `omicNormApplyRuvDesign` (Skip entry gives skip, declared design its id, legacy the radio); the summary line reads the same field. Also the run start's grouping warning uses `skip` for the Skip entry (same hidden-radio artefact, one line). Test T8 (both omics: defaults record skip and the summary says "RUV mode: skip"; declared design records its id; legacy records manual). | R/utils_workflow_saved_exports.R, R/mod_omic_norm.R |
| F-02 | Counted-run driver mirrored: skip sets `ruv_design = none`; other modes set `ruv_design = legacy` first (lipid/metab step only; the trx step is unchanged). msrval notes for KIT-299 below. | tools/profiling/workflow_kit_driver.R |
| F-03 | `omicNormSkipEntry` sets the `none` RUV result at a Skip-entry run's start (as proteomics does), clearing the earlier summary and association table. Test T9. | R/mod_omic_norm.R |
| F-04 | The superseded KIT-312 NEWS paragraph deleted; `git diff 7eac7f07 -- NEWS.md` shows KIT-315's paragraph and the sentence below only. | NEWS.md |
| F-05 | Three strings corrected (list below); NEWS Skip sentence names the held-list case; NEWS "MULTISCHOLAR_TEST_FEATURES=1 now shows only the RUV design choices" rewritten (section 7). Test T10. | R/mod_omic_norm_panels.R, NEWS.md |
| F-06 | No change (F-01's row exercises the browser default against a base-equal expectation: on base it records skip). | |
| F-07 | runs.tsv has every run with job-minutes; section 7 statement below; ticket front matter ticket_revision 1.2. | this folder, tickets/kit/KIT-315.md |
| F-08 | No change. Headless drivers reach Automatic through a NULL `ruv_design` (R/mod_omic_norm.R, the choice is NULL); not reachable in the browser. KIT-313 and KIT-314 must not rely on it. | |

## KIT-299 notes (msrval harness, docs/qa/workflow-execution/kit/kit-159/harness/msrval/R/arms.R:197-234)
- `valArmRuvDesign("none")` on lipid/metab (gate TRUE) now runs the legacy Skip request, so it equals `valArmRuvOff`; it is no longer the declared none there.
- `valArmRuvCalibrated` expects `groups_all_features` as the lipid/metab default; on a KIT-315 head the default is the Skip entry, so that expectation will fail loudly.
- `valArmRuvLegacy` sets the gate FALSE and is unaffected.
- Correction (second pass, audit R-2): the first-pass driver set `norm-ruv_design` unconditionally, so on a pinned build without the panel (kit_032, kit_065, kit_081/082) the lipid/metab normalisation step would have stopped at the wait budget. The driver now waits for `norm-ruv_mode` (present on every build); if `norm-ruv_design` exists it uses the new sequence, else the old single `ruv_mode` set (Skip included), so those builds take the old path.
- Record: no lipid/metab binding uses the changed driver until a lifecycle member has run on a pinned build and on a KIT-315 build; that lifecycle belongs to the 0.9.2 counted re-run preparation (KIT-299), not to KIT-315.

## Section 7 statement (counted runs with test-feature defaults)
No counted lipid/metab run used test-feature defaults. Basis: `tools/profiling/workflow_kit_driver.R` and `docs/qa/workflow-execution/kit/bindings-generator.R` set no `MULTISCHOLAR_TEST_FEATURES`; grep of R, JSON, shell, workflow and markdown files outside tickets/data finds the variable only in the KIT-240/250/251/265 journey and gate probes (non-counted), `kit-237/journey-win.R` (non-counted lane), packaging/electron/entry.R, distributable.yml, NEWS and the ledger. The counted bindings run on builds that predate KIT-315.

## Owner wording list (VAL-560 F batch; every new or changed lipid/metab string, old to draft; final wording is the owner's)
1. `none` row label (lipid/metab): old (declared none, test features only) "Skip RUV (default)" is the tab's earlier VAL-469 string reused; draft "Skip RUV (default)", and "Skip RUV" when a supplied control list is held and `supplied_controls` is pre-selected. R/utils_omic_gui_config.R (`omicGuiRuvTableFeature`), R/mod_omic_norm_panels.R (`omicNormRuvMarkTable`).
2. `none` row note and source: unchanged text ("Only when little unwanted variation is expected. False discoveries stay near the 5% target, but almost no real differences are found when the signal drifts during the run."); its measured figures (FDP 0.059, power 0.003) are now shipped text.
3. The "Recommended" tier label is not shown in lipid/metab (OQ-2); other omics unchanged.
4. Help text under the options. Old: "Whichever approach you choose, the corrected values are still calculated and used for the plots, the exported tables and the multi-omics integration. The approach decides what the differential test uses: in the recommended approach and those valid with conditions, the test is run on the uncorrected values with the estimated factors included as covariates." Draft (lipid/metab only): "Unless you choose Skip RUV, the corrected values are still calculated and used for the plots, the exported tables and the multi-omics integration; with Skip RUV nothing is corrected. The approach decides what the differential test uses: in the approaches valid with conditions, the test is run on the uncorrected values with the estimated factors included as covariates." R/mod_omic_norm_panels.R (`omicNormRuvDesignSection`).
5. Legacy radio under the design `legacy` offers Automatic and Manual only (the "Skip RUV" choice moved to the design list; no new text).
6. NEWS Features sentence (KIT-315): "Lipidomics and metabolomics now offer every RUV method that the other omics offer, in the normalisation tab (...). "Skip RUV" stays the pre-selected choice, unless you have supplied a control list (then the method that uses your list is pre-selected), and a default run is unchanged."
7. NEWS (KIT-312 paragraph, section 7): old "The test setting `MULTISCHOLAR_TEST_FEATURES=1` now shows only the RUV design choices." Draft: "The RUV design choices that the test setting `MULTISCHOLAR_TEST_FEATURES=1` showed for lipidomics and metabolomics are now shown in every omic by default (KIT-315; draft wording for the owner)."

## Second pass (audit Addendum 1: R-1, R-2 and factual text fixes)
- R-1: `R/utils_workflow_saved_exports.R` passes `omicNormRuvInput(input, workflowData)` to `omicNormEffectiveRuvMode`; T8 gains a held-list row (default `supplied_controls`; the export and the summary record it).
- R-2: driver as above; one static-read row in `tests/testthat/test-workflow-kit-harness.R`.
- Factual text fixes (drafts; replace items 4, 6 and 7 of the wording list above): help text for lipid/metab now reads "with the approaches that estimate factors from your data or your controls (all except Automatic and Manual), the test is run on the uncorrected values with the estimated factors included as covariates"; NEWS KIT-315 sentence: "the same RUV choices as the other omics" and "a default run is unchanged, unless you have supplied a control list: then the pre-selected choice is the RUV that uses your list, and a default run is corrected"; NEWS test-features sentence adds that the setting no longer changes the screen (its remaining effect is to keep the application in the R process) and that under it the lipid/metab pre-selection moved from the estimate from all features to Skip RUV; the stale `packaging/electron/entry.R` comment (lines 13-15) now says the panel is on by default.
- First-pass runs 47414754601, 47414749898, 47414744595 filled in runs.tsv.

## Closing notes (audit Addendum 2)
- (a) The R-2 row in `tests/testthat/test-workflow-kit-harness.R` is a static read of the driver's structure (the wait for `norm-ruv_mode`, the probe, both branches). It executes neither branch. The behaviour proof is the KIT-299 lifecycle member on a pinned build and on a KIT-315 build.
- (b) Two factual notes for the owner wording list (the auditor's):
  - Help text (item 4): Automatic and Manual also estimate factors; they differ in that the test then uses the corrected values rather than the uncorrected values with the factors as covariates. "All except Automatic and Manual" names that difference but the owner may want to say it in words.
  - NEWS test-features sentence (item 7): "under that setting the lipid/metab pre-selection moved from the estimate from all features to Skip RUV" holds only without technical replicates (with them the earlier pre-selection was the technical-replicate design).
