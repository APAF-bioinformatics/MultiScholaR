# Owner wording batch for 0.9.1 (ledger VAL-503)

Compiled 2026-12-02 from origin/v0.9-staging (a3d0d4e3b) and the branches kit-304, kit-306, kit-286 and kit-303-impl. Read only; no R was run.

## How to answer

Reply "all ok", or go item by item with "ok" or your edit (for example "7: ok", "12: <your sentence>"). Where an item has a suggested draft, "use suggested" is a valid answer. Your wording replaces the draft; the number, ticket and place are given so the edit can be applied exactly.

Items marked **may still change** belong to tickets that are still being repaired (KIT-303, KIT-306). Their sentences are drafts of a moving target; the wording you set will be carried over, but the text around it, the figures or the place it shows may move.

Conventions in the drafts: N, M, R, P, k, %d and `{...}` are filled in by the program when the text is shown.

**44 items; 14 marked "may still change".**

| Group | Items |
|---|---|
| A. Normalisation stops | 1 to 7 |
| B. Summary refusals | 8 to 9 |
| C. RUV choices, tooltips and test-time messages | 10 to 29 |
| D. DIA size limits | 30 to 38 |
| E. NEWS | 39 to 44 |

---

## A. Normalisation stops

### 1. Stop sentence, when the RUV correction itself failed (KIT-305)
- **Where:** `R/utils_workflow_omics_actions.R:519-526` (`omicsRuvStoppedText`, on origin/v0.9-staging). Shown in the log and as an error notice that stays on screen. Lipidomics and metabolomics.
- **Draft:**
> The normalisation is not finished: the correction for unwanted variation (RUV) could not be applied, so the data have not been corrected. Choose fewer unwanted factors, a larger set of control features, or another RUV option (Skip RUV runs the normalisation without correction), then run the normalisation again. The next steps stay unavailable until it has run.
- **Tells the user:** the run stopped at RUV, the data are uncorrected, what to change, and that later steps are locked.
- **Accuracy note:** none from the audit. (Audit AUDIT-KIT-305 I07 (b) asked the notice to stay on screen; it does.)

### 2. Stop sentence, when another step of a RUV-requesting run failed (KIT-305)
- **Where:** same function, `R/utils_workflow_omics_actions.R:519-523`. Same display.
- **Draft:**
> The normalisation is not finished: a step of the run failed (the error is shown above), so the next steps stay unavailable. Run the normalisation again.
- **Tells the user:** the run did not finish for a reason other than RUV; run it again.
- **Accuracy note:** none. "Shown above" is true on the in-process route; on the managed route the order of log lines differs (AUDIT-KIT-305 I07 (d), cosmetic).

### 3. Apply and Skip notice after a stopped run (KIT-305)
- **Where:** `R/mod_omic_norm.R:632-638` (`omicNormStoppedNotice`). A warning that stays, shown when the user presses Apply or Skip in the correlation step.
- **Draft:**
> The last normalisation run stopped before the correction for unwanted variation was applied, so this step is not available. Change the RUV settings and run the normalisation again.
- **Tells the user:** why Apply and Skip do nothing, and what to do.
- **Accuracy note:** none.

### 4. DIA with limpa: failed RUV-III request, notice (KIT-306) - may still change
- **Where:** `R/mod_prot_norm_workflow_helpers.R:142-143` (`protNormRuvFailedTexts()$stopped`, on kit-306). Appended to "Error computing the RUV-III covariates: ..." in the tab's notice (10 s) and its summary text (`:347`).
- **Draft:**
> The normalisation is not finished: the RUV-III step did not run, so the data have not been corrected. Compute the RUV-III covariates again (with other settings if needed), or choose Skip RUV to go on without the correction.
- **Tells the user:** the RUV-III step failed; recompute it or skip it.
- **Accuracy note (AUDIT-KIT-306 O-1):** "the data have not been corrected" is imprecise in covariates mode, which never corrects the matrix (the factors go into the model; the tab's own success text says the quantified matrix is unchanged). Suggested: "the RUV-III factors are not in the model". Suggested draft: "The normalisation is not finished: the RUV-III step did not run, so the RUV-III factors are not in the model. Compute the RUV-III covariates again (with other settings if needed), or choose Skip RUV to go on without the correction."
- Display note from the same audit: this notice lasts 10 s.

### 5. DIA with limpa: the correlation step while the failure stands (KIT-306) - may still change
- **Where:** `R/mod_prot_norm_workflow_helpers.R:144-145` (`$correlation`). Replaces the "Ready for differential expression analysis." sentence and the notice (a warning, 10 s) in `R/mod_prot_norm_correlation_helpers.R:417-419`.
- **Draft:**
> The normalisation is not finished: the RUV-III step did not run. Compute the RUV-III covariates again, or choose Skip RUV, before the differential analysis.
- **Tells the user:** the correlation step ran but the tab is not complete; fix RUV first.
- **Accuracy note:** none (it does not say the data are uncorrected).

### 6. DIA with limpa: differential analysis refusal (KIT-306) - may still change
- **Where:** `R/mod_prot_norm_workflow_helpers.R:150-151` (`$da`), shown by `R/mod_prot_da_handlers_run_analysis.R:51` as an error notice that stays.
- **Draft:**
> The differential analysis cannot run yet: the RUV-III step did not run, so the data have not been corrected. Go back to the normalisation tab and compute the RUV-III covariates again, or choose Skip RUV to go on without the correction.
- **Tells the user:** the analysis will not start until RUV-III has run or is skipped.
- **Accuracy note:** same as item 4 ("the data have not been corrected"). Suggested: "The differential analysis cannot run yet: the RUV-III step did not run, so the RUV-III factors are not in the model. Go back to the normalisation tab and compute the RUV-III covariates again, or choose Skip RUV to go on without the correction." Also pinned verbatim in a second test file (AUDIT-KIT-306), so a change must update both.

### 7. DIA with limpa: the tab's session export refusal (KIT-306) - may still change
- **Where:** `R/mod_prot_norm_workflow_helpers.R:146-147` (`$export`), shown at `:1129` (error, 10 s).
- **Draft:**
> The session cannot be exported yet: the RUV-III step did not run, so the RUV-III factors are not in the model. Compute the RUV-III covariates again, or choose Skip RUV, then export.
- **Tells the user:** nothing was exported, and why.
- **Accuracy note:** none; this one already uses the "factors are not in the model" form the audit suggests for items 4 and 6.

---

## B. Summary refusals

### 8. Summary saves after a stopped RUV run, lipidomics and metabolomics (KIT-305)
- **Where:** `R/mod_omic_norm.R:643-647` (`omicsRuvFailedSummaryText`), raised from `R/utils_workflow_summary.R:97`. Appears after the program's own prefix: "The session could not be saved: ..." (Save Workflow Arguments), "Report generation failed: ..." or "Export failed: ...".
- **Draft:**
> The last normalisation run asked for a correction for unwanted variation (RUV) that could not be applied, so the data are not corrected and nothing was saved. Change the RUV settings (or choose Skip RUV) and run the normalisation again before saving.
- **Tells the user:** nothing was saved, because the last run's correction failed.
- **Accuracy note:** none.

### 9. Summary saves while a DIA-with-limpa RUV-III failure stands (KIT-306) - may still change
- **Where:** `R/mod_prot_norm_workflow_helpers.R:148-149` (`$summary`), raised from `R/utils_workflow_summary.R:92`; same prefixes as item 8.
- **Draft:**
> The results cannot be saved yet: the RUV-III step did not run, so the RUV-III factors are not in the model. Go back to the normalisation tab and compute the RUV-III covariates again, or choose Skip RUV, then save.
- **Tells the user:** nothing was saved, and what to do on the normalisation tab.
- **Accuracy note:** none. Proteomics uses this sentence, lipidomics and metabolomics use item 8; the owner may want one common sentence (the ledger's VAL-504 settled that limpa follows its own rule).

---

## C. RUV choices, tooltips and test-time messages

### Labels (KIT-304, branch kit-304)

### 10. Proteomics "Automatic" option label
- **Where:** `R/utils_omic_gui_config.R:2145` (before: "Automatic (recommended)").
- **Draft:** `Automatic`
- **Tells the user:** the first RUV-III option on the classic proteomics tab; "(recommended)" is dropped because the recommended approach is now chosen in the design section.
- **Accuracy note:** none.

### 11. Transcriptomics "Automatic" option label
- **Where:** `R/utils_omic_gui_config.R:3122` (before: "Automatic (recommended)").
- **Draft:** `Automatic`
- **Tells the user:** as item 10, for transcriptomics.
- **Accuracy note:** none.

### 12. Limpa RUV-mode label
- **Where:** `R/mod_prot_norm_workflow_helpers.R:61` (before: "RUV-III factors as covariates (recommended)").
- **Draft:** `RUV-III factors as covariates (earlier controls)`
- **Tells the user:** this covariates mode uses the controls found by the earlier search, no longer the recommended default. The other two choices stay "RUV-III correction of the quantified matrix" and "Skip RUV".
- **Accuracy note:** none.

### 13. Non-limpa proteomics "Automatic" label (workflow helper)
- **Where:** `R/mod_prot_norm_workflow_helpers.R:63` (before: "Automatic (recommended)"); the other choices there are "Manual (advanced users)" and "Skip RUV (troublesome datasets)".
- **Draft:** `Automatic`
- **Tells the user:** as item 10, in the code path that builds the choices.
- **Accuracy note:** none.

### Tooltips on the "Approach of earlier versions" options (KIT-304)

### 14. Classic proteomics (DIA, label-free, TMT), earlier approach
- **Where:** `R/utils_omic_gui_config.R:1827-1843` (`omicGuiRuvTableClassic`, row `legacy`). The title text of the option.
- **Draft:**
> Approach of earlier versions: the unwanted variation is estimated and taken out of your values, and the groups are then compared on the cleaned values. With few missing values: when 2 factors were removed and 12, 8 or 6 samples in two groups were compared, 8, 11 or 19 in 100 proteins that truly did not differ had a p-value below 0.05 (5 are expected). In an earlier set of simulations without missing values, 8.2 in 100 of the proteins this approach reported were not truly different, against 5.1 in 100 for the recommended approach, which puts the factors in the test instead of subtracting them. With many missing values (measured before this version's change to how missing values are handled): with 25% of the values missing, 37 in 100 proteins that truly did not differ and had no degrees of freedom left had a p-value below 0.05; with half of the values missing (the simulator's label; also measured before that change), 9.9 in 100 of the proteins reported were not truly different, against 6.2 in 100 for the recommended approach (5 are expected). With many missing values the recommended approach also reported slightly more false discoveries than the target in simulation (6.2 in 100 against 5); for lipids and metabolites measured in only a few samples its estimates could be far off, which has not been checked for proteins. Use it to reproduce an analysis made with an earlier version, or to compare. Simulated data only.
- **Tells the user:** how often the earlier approach reports false differences, with numbers from simulation, and when to use it.
- **Accuracy notes (AUDIT-KIT-304 W-2, ticket section 6.2):** the two missing-value figures (37 in 100; 9.9 against 6.2) came from the correction that KIT-301 replaced; the draft already says "measured before this version's change". The S5/S6 figures are from KIT-124 base-round arms 3 and 7, not the shipped arms, hence "an earlier set of simulations". "Half of the values missing" is the simulator's label; the realised share was not read. The 8, 11, 19 figures are for the test as it was before KIT-303; the ticket plans to replace them with post-fix figures from KIT-303 stage 2 once KIT-303 has merged (commit 2), so these numbers are expected to change.

### 15. DIA with limpa, "factors in the test" earlier approach (covariates mode)
- **Where:** `R/utils_omic_gui_config.R:1895-1899` (`omicGuiRuvTableDiaLimpa`, row `legacy`).
- **Draft:**
> Approach of earlier versions with the factors in the test: the factors are included in the test as covariates, but the control proteins and the number of factors come from the earlier search. In simulation, 29 in 100 of the proteins it reported were not truly different in the reference scenario, and 44 in 100 in the worst scenario tested (5 are expected). Use it to reproduce an analysis made with an earlier version, or to compare. Simulated data only.
- **Tells the user:** the factors are in the test, but the controls come from the old search, and it reported many false discoveries in simulation.
- **Accuracy note (ticket section 6.2 point 5):** 29 in 100 is a mean false discovery proportion among reported proteins (0.290), not a null rate; the wording "reported ... not truly different" is the right reading.

### 16. DIA with limpa, correction mode ("values corrected before the test")
- **Where:** `R/utils_omic_gui_config.R:1907-1913` (`omicGuiRuvTableDiaLimpa`, row `legacy_correction`).
- **Draft:**
> Approach of earlier versions, correction mode: the unwanted variation is estimated and taken out of your values, and the groups are then compared on the cleaned values. The earlier test did not count the degrees of freedom the removal used up. In simulation, 8 to 47 in 100 of the proteins reported were not truly different across the scenarios tested (5 are expected). With many missing values the recommended approach also reported slightly more false discoveries than the target in simulation; for lipids and metabolites measured in only a few samples its estimates could be far off, which has not been checked for proteins. Use it to reproduce an analysis made with an earlier version. Simulated data only.
- **Tells the user:** the same remove-then-test caveat for limpa, with a range of false-discovery figures.
- **Accuracy notes:** the figures are KIT-124 S2 arm 3 for the route before KIT-303 and stay valid after KIT-301 (limpa's matrix is complete; AUDIT-KIT-304 W-2). They describe the test before KIT-303's adjustment, which the ticket plans to replace with KIT-303 stage 2's limpa table. "The earlier test did not count the degrees of freedom" is no longer true once KIT-303 merges (VAL-501, item 29); expect this sentence to need a rewrite then. The audit also records (KIT-303, VAL-507) that the excess is reduced, not removed, after the adjustment.

### 17. Transcriptomics, earlier approach
- **Where:** `R/utils_omic_gui_config.R:1966-1970` (`omicGuiRuvTableTrx`, row `legacy`).
- **Draft:**
> Approach of earlier versions: the factors are included in the test, but the control genes (the least significant genes of a first test) and the number of factors come from the earlier search. In simulation, 30 in 100 of the genes reported were not truly different when the unwanted variation was tied to the groups at a correlation of 0.3, and 72 in 100 at 0.6 (5 are expected); at most 5.4 in 100 in the other scenarios tested. Use it to reproduce an analysis made with an earlier version.
- **Tells the user:** where the earlier controls come from and how badly it did in two stress scenarios.
- **Accuracy note:** none from the audit.

### 18. The missing-values sentence (VAL-496, corrected form)
- **Where:** inside items 14 (`:1839-1843`) and 16 (`:1911-1913`) on kit-304.
- **Draft:**
> With many missing values the recommended approach also reported slightly more false discoveries than the target in simulation (6.2 in 100 against 5); for lipids and metabolites measured in only a few samples its estimates could be far off, which has not been checked for proteins.
- **Tells the user:** the recommended approach is not perfect with many missing values, and the lipid/metabolite concern is not checked for proteins. (The limpa form, item 16, omits the "(6.2 in 100 against 5)" figure.)
- **Accuracy note:** the 6.2 in 100 is KIT-124 base round S1/S6 arm 7 ("half of the values missing" label), not a shipped arm. The ticket's own sentence says "the owner sets the wording".

### Existing texts that commit 1 turns into the default view (KIT-304 W-3, W-4)

### 19. Limpa covariates panel sentence (W-3)
- **Where:** `R/mod_prot_norm_observer_helpers.R:100` (kit-304; unchanged by KIT-304).
- **Draft:**
> After the correlation filter the negative-control sweep chooses k and the controls. Covariates: the W factors are appended to the design for the DA model and the quantified matrix is not corrected. Correction: the quantified matrix and the DPC EList are corrected (Y - W alpha) and the DA model carries no W terms.
- **Tells the user:** how k and the controls are chosen, and the difference between the covariates and correction modes.
- **Accuracy note (AUDIT-KIT-304 W-3):** wrong for the new default, which uses all proteins and the estimated k, not the sweep. Reverted to commit 2 because the sentence is in a stored GUI-entry test; the tag waits for commit 2 (VAL-493). The sentence also uses internal vocabulary ("W factors", "DPC EList", "Y - W alpha", "k") that the audience will not know. No suggested draft in the audit; it is yours. What remains true under the earlier-version choice: the sweep chooses k and the controls there only.

### 20. Limpa "groups, all proteins" note (W-4)
- **Where:** `R/utils_omic_gui_config.R:1863-1868` (kit-304; visible note beside the recommended option).
- **Draft:**
> The general-purpose choice. In every scenario tested up to a correlation of 0.3 with the groups it did as well as an analysis that was given the true unwanted factor (5.3% false discoveries with unwanted variation tied to the groups, correlation 0.3). With unwanted variation tied to the groups at a correlation of 0.6 it had 6.6% false discoveries, against 4.7% for an analysis given the true unwanted factor, and 9.4% of simulated data sets had more than 10% false discoveries, against 0.6%. Measured with the fastlimpadpc engine; expected to hold for the limpa engine, not measured there.
- **Tells the user:** how well the recommended choice did in simulation, with the figures at two correlations.
- **Accuracy note (AUDIT-KIT-304 W-4):** "In every scenario tested up to a correlation of 0.3" is too strong: with 3 samples per group and the factor tied at 0.3 it falls outside a limit (`kit-124/outcome.md:784`). The text is the owner's (decision M42); no corrected draft in the audit.

### 21. Transcriptomics "groups, all genes" note (W-4)
- **Where:** `R/utils_omic_gui_config.R:1932-1934`.
- **Draft:**
> The general-purpose choice. In every scenario tested it did as well as an analysis that was given the true unwanted factor (5.2% false discoveries with unwanted variation tied to the groups at a correlation of 0.6).
- **Tells the user:** the recommended transcriptomics choice matched an analysis given the true factor in simulation.
- **Accuracy note (AUDIT-KIT-304 W-4):** "In every scenario tested" is not true: with 3 samples per group and three factors it makes no calls (`kit-124/outcome.md:794`). No corrected draft in the audit.

### 22. Proteomics "conditions" sentence (W-4)
- **Where:** `R/utils_omic_gui_config.R:2206` (kit-304; the code comment above it says "until the stress cells of these two simulators are scored").
- **Draft:**
> The simulations covered up to 25% missing values and 6 or more samples per group.
- **Tells the user:** the range of conditions behind the proteomics figures.
- **Accuracy note (AUDIT-KIT-304 W-4):** understates what was simulated; the stress cells covered 3 per group and 50 % missing by label. The panel figures are the core cells' (25 % and 6 or more per group), so the sentence is true of those figures but not of everything simulated. The ticket notes the cells are now scored, so this becomes shipped text. No corrected draft in the audit.

### Remove-then-test, KIT-303 (branch kit-303-impl) - all "may still change"

### 23. Tooltip beside the opt-in "remove then test" switch (KIT-303 ticket draft) - may still change
- **Where:** ticket section 10 item 1 (`tickets/kit/KIT-303.md`). Not in the code on kit-303-impl: KIT-304 places the tooltip (items 14 to 17), so this is the KIT-303 version for you to merge with those.
- **Draft:**
> Remove then test. The unwanted variation is subtracted from your values and the corrected values are tested. With few missing values this gives results close to the default (factors in the model) [__ differences in the list of features reported, from the stage 2 table]. With many missing values, features measured in only a few samples are [tested with fewer samples than they appear to have / listed as not tested] and the two options can disagree more [__]. The default keeps your measured values and accounts for the unwanted factors inside the test.
- **Tells the user:** what the opt-in option does and how it differs from the default.
- **Accuracy note:** the bracketed figures were never filled in; the ticket says the "few" and "many" sentences are to be written from the stage 2 result. The remedy that shipped is (a1) and features with no residual degree of freedom are listed as not tested, so the alternative in square brackets resolves to "listed as not tested". Treat as superseded in part by the KIT-304 tooltips (14 to 17), which carry their own figures.

### 24. Warning when the opt-in switch is chosen (KIT-303 ticket draft) - may still change
- **Where:** ticket section 10 item 1, second text. Not in the code on this branch.
- **Draft:**
> This option removes the unwanted variation from your values and then tests them. [Without the adjustment: the test cannot tell that part of the variation has already been removed, so it counts your samples as more informative than they are; in our simulations about [__] in 100 of the features that truly do not differ were reported as different, where 5 in 100 are expected, and more when only a few samples are measured.] [With (a1): the p-values allow for the removed variation: [__] in 100 true non-differences are reported, close to the 5 expected.] For the default analysis choose factors in the model.
- **Tells the user:** the trade-off of the opt-in option.
- **Accuracy note:** the ticket draft has two alternative bracketed branches and blanks; the audit (K303I-06 and VAL-507) says the shipped adjustment (a1) reduces the excess but does not remove it ("about half to two-thirds"), so the second branch's "close to the 5 expected" is too strong for limpa and for few samples. Suggested: "the p-values allow for the removed variation, which reduces but does not remove the excess; with 10 % or more of the values missing, about 6 to 7 in 100 features that truly do not differ were still reported (5 are expected)". Figures from the results record.

### 25. Refusal: the model has a term RUV did not take into account (KIT-303; VAL-492) - may still change
- **Where:** `R/func_general_ruv_da_adjustment.R:107-115` on kit-303-impl, raised when the differential analysis starts. The ticket's draft (section 10, 2b) is in the same spirit.
- **Draft (three lines, the last differs by omic):**
> This analysis cannot use the remove-then-test option, because the model includes {term} besides the groups.
> The unwanted-variation correction does not take {this term / these terms} into account, so testing the corrected values would give p-values that cannot be trusted.
> Proteomics and DIA with limpa: Please use the default option, which puts the unwanted factors into the test itself, or take the term out of the model.
> Lipidomics and metabolomics: Please run the analysis without RUV, or use the option that puts the unwanted factors into the test itself where it is offered, or take the term out of the model.
- **Tells the user:** the opt-in option cannot be used with a model such as groups plus batch; here is what to do instead.
- **Accuracy note (AUDIT-KIT-303-impl K303I-06):** the proteomics and limpa pointer is true only once KIT-304 has made "factors in the model" the proteomics default (VAL-491). If KIT-303 merges before KIT-304 the pointer is wrong in between; merge them together or accept a short window. Both precede 0.9.1.

### 26. Log note: the adjustment was applied (KIT-303; VAL-499) - may still change
- **Where:** `R/func_general_ruv_da_adjustment.R:122`; logged by proteomics (`R/func_prot_da_model_methods.R`), lipidomics and metabolomics per assay.
- **Draft:**
> RUV removed %d factor%s: the test's residual degrees of freedom are reduced by %d and its variance rescaled. If runs were removed after RUV the adjustment is conservative.
- **Tells the user:** how many factors were removed and what the test now allows for.
- **Accuracy note:** none from the audit. Internal vocabulary: "residual degrees of freedom" and "variance rescaled"; the ticket's own plain draft (section 10 item 2) is "The test allows for the [k] unwanted factors removed from each feature. [n] features were measured in too few samples to be tested after this and are listed as not tested."

### 27. Log note: technical replicates are not adjusted (KIT-303; VAL-500) - may still change
- **Where:** `R/func_general_ruv_da_adjustment.R:118-119`.
- **Draft:**
> RUV removed %d factor%s; the design declares technical replicates, so the test is not adjusted for them (measured in one simulated design: the unadjusted test is not inflated there, an adjustment would be over-conservative).
- **Tells the user:** why no adjustment was made for designs with technical replicates.
- **Accuracy note (AUDIT-KIT-303-impl K303I-06):** the audit asked for "in one simulated design" to be added; the draft has it. Correct for the one measured design (P5); this is the only design checked.

### 28. Log lines: proteins that cannot be tested after the adjustment (KIT-303) - may still change
- **Where:** `R/func_prot_da_model_methods.R:376-377` (limpa) and `R/func_prot_da_model_stats.R:277` and `:329` (classic and DIA).
- **Drafts:**
> differentialAbundanceAnalysisHelper: %d protein(s) have no residual degree of freedom left after the %d RUV factor(s); they are NOT TESTED, are left out of the table and are listed in the record (da_model$ruv_df_adjustment$not_tested)
> runTestsContrasts: %d protein(s) have no residual degree of freedom left after the %d RUV factor(s) and are not tested
- **Tells the user:** how many proteins could not be tested after the correction.
- **Accuracy note:** none from the audit. The first line shows an internal object path (`da_model$ruv_df_adjustment$not_tested`) and function name; the audience rule would drop both.

### 29. Limpa correction-mode warning (KIT-303; VAL-501, VAL-507) - may still change
- **Where:** `R/func_prot_da_model_methods.R:383-385` (log line printed at the start of the differential analysis; `WARNING` prefix included).
- **Draft:**
> WARNING - the correction mode subtracts the unwanted variation and then tests the corrected values; even with this adjustment its p-values stay optimistic, more so with few samples. The default covariates mode puts the unwanted factors into the test itself and is better.
- **Tells the user:** the correction mode is still optimistic and the default is better.
- **Accuracy note (AUDIT-KIT-303-impl K303I-06):** the text is the audit's suggested form already ("stay optimistic, more so with few samples"); the excess remains at 6 per group (6.1 % against 4.8 %) and is larger at 3 per group (8.8 to 9.1 %). VAL-507 (owner, 2026-12-02): the mode stays offered as an opt-in with the adjustment and this steering warning; "the excess is reduced, not removed". The final text is yours (ticket Q5).

---

## D. DIA size limits (KIT-286, branch kit-286)

Each sentence is shown after the step's own prefix "Error applying <step>: " and always ends with " Nothing from this step was saved." (appended in `abortDIASizeLimit`, `R/func_prot_qc_filtering_progress_helpers.R:786`). The program fills N, M, R, P. Current limits: N = 40,000 (entries and protein groups), M = 240,000 (peptide sequences), runs 10,000, entries per group 10,000, annotation 64 MiB. Audit note for all seven (AUDIT-KIT-286-impl, ruling): each says what is counted and the limit, says nothing was saved, and gives no scientific advice; the audit's owner item 6 removed the advice.

### 30. Too many different entries in Protein.Ids
- **Where:** `R/func_prot_qc_filtering_progress_helpers.R:770-772` (kind `entries`; first refusal, at the Q-value step).
- **Draft:**
> The DIA-NN report has more than N different entries in its Protein.Ids column; this version of MultiScholaR handles DIA data with at most N. Nothing from this step was saved.
- **Tells the user:** the report is over the entry limit.
- **Accuracy note:** none.

### 31. Too many protein groups
- **Where:** `:773-775` (kind `groups`; used in several steps and the annotation lookup).
- **Draft:**
> This data set has more than N protein groups; this version of MultiScholaR handles DIA data with at most N protein groups. Nothing from this step was saved.
- **Tells the user:** the number of protein groups is over the limit.
- **Accuracy note:** none.

### 32. Too many runs
- **Where:** `:776-777` (kind `runs`).
- **Draft:**
> This data set has more than 10,000 runs; this version handles at most 10,000. Nothing from this step was saved.
- **Tells the user:** the run limit (unchanged).
- **Accuracy note:** none.

### 33. Too many peptide sequences
- **Where:** `:778-779` (kind `peptides`).
- **Draft:**
> This data set has more than M different peptide sequences; this version handles at most M. Nothing from this step was saved.
- **Tells the user:** the peptide limit (240,000).
- **Accuracy note:** none.

### 34. Runs times peptides need too much memory
- **Where:** `:780-781` (kind `workspace`).
- **Draft:**
> This data set has R runs and P different peptide sequences, which together need more memory for the peptide counts than this step allows. Nothing from this step was saved.
- **Tells the user:** neither count is over its own limit but the two together are too big.
- **Accuracy note:** the ticket says showing R and P is engineering and the sentence is the owner's.

### 35. Protein annotation too large
- **Where:** `:782` (kind `annotation_bytes`).
- **Draft:**
> The protein annotation of this data set is too large for this step (more than 64 MiB). Nothing from this step was saved.
- **Tells the user:** the annotation lookup is over its size limit.
- **Accuracy note:** none.

### 36. One protein group lists too many entries
- **Where:** `:783-785` (kind `group_entries`).
- **Draft:**
> One protein group lists more than 10,000 different protein entries; this version handles at most 10,000 per group. Nothing from this step was saved.
- **Tells the user:** a single group is over the per-group entry limit.
- **Accuracy note:** none.

### 37. Annotation step: protein identifiers too large (detail)
- **Where:** `R/func_prot_annotation_uniprot_full_helpers.R:415-416` (the reason shown for an annotation step that was not attempted, KIT-175 record).
- **Draft:**
> the protein identifiers of the data are too large for the annotation step to read (more than 64 MiB)
- **Tells the user:** why annotation was skipped, for the size branch.
- **Accuracy note:** none.

### 38. Annotation step: too many protein groups (detail)
- **Where:** `R/func_prot_annotation_uniprot_full_helpers.R:417-419`.
- **Draft:**
> the data have more than 40,000 distinct protein groups, the most the annotation step reads
- **Tells the user:** why annotation was skipped, for the group-count branch.
- **Accuracy note:** none.

---

## E. NEWS

### 39. KIT-305: lipidomics and metabolomics, stopped RUV run
- **Where:** `NEWS.md:90-99` on origin/v0.9-staging.
- **Draft:**
> Lipidomics and metabolomics normalisation: when RUV was requested and the run stopped before its result was delivered (for example Manual with more unwanted factors than there are control features measured in every sample), the normalisation tab no longer counts the run as complete. The correlation filter (Apply and Skip), the session export and the differential abundance tab stay unavailable until a run succeeds, each with a notice saying why, and the stop is shown with what to change (fewer factors, more controls or another RUV option). The Summary's Save Workflow Arguments (which also writes the integration input), report and session-state export are refused too, with a message, until a run whose RUV result is delivered, or a Skip RUV run, succeeds (or the normalisation is reset); the data are not rolled back. Before, the tab showed the error but let the analysis go on to differential abundance, and to the Summary's saves, on uncorrected data. The classic DIA proteomics route already refused such a run without keeping its result; the DIA with limpa route's optional RUV covariates step is not changed (KIT-305, VAL-494, VAL-497).
- **Tells the user:** what changed for lipid and metabolite normalisation after a failed RUV run.
- **Accuracy note (AUDIT-KIT-305 I05, I08):** the closing sentence says the DIA-with-limpa step "is not changed"; KIT-306 (item 41) changes it. The KIT-306 NEWS says "The lipidomics and metabolomics tabs are a separate change". After both merge, reconcile the two entries. Also: Skip and Apply used to refuse silently; item 3 now says why.

### 40. KIT-304: new default for unwanted variation
- **Where:** `NEWS.md:834-844` on kit-304 (marked "DRAFT, the owner's wording").
- **Draft:**
> (DRAFT, the owner's wording) Proteomics (DIA, label-free, TMT, and DIA with limpa) and transcriptomics: the normalisation tab now opens with the recommended way of handling unwanted variation. For DIA, label-free and TMT, the estimated factors are now included in the differential test instead of being subtracted from the values first. For DIA with limpa and for transcriptomics the factors were already in the test; they are now estimated from all proteins or genes within the groups, with their number estimated, instead of from the controls and number the earlier search chose. The corrected values are still calculated for the plots, the exported tables and the multi-omics integration. The earlier approach remains available under 'Approach of earlier versions', with the measured false discovery rates beside it. Estimating the number of factors needs the R package sva (included in the installers). Saved analyses replay as they were made; scripts that name no approach still run the earlier one, and scripts that name an approach now get it (proteomics and transcriptomics). Lipidomics and metabolomics are unchanged (KIT-304, VAL-491, VAL-495). Simulated data only.
- **Tells the user:** the default changed to factors in the test, how the limpa and transcriptomics defaults changed, and that old analyses replay as they were.
- **Accuracy note:** the W-1 repair (AUDIT-KIT-304) is applied: the limpa and transcriptomics factors were already in the test. The "(DRAFT, the owner's wording)" tag must be removed when you set the wording. "Scripts that name no approach still run the earlier one" is for you to confirm against VAL-491.

### 41. KIT-306: DIA with limpa, failed RUV-III request - may still change
- **Where:** `NEWS.md:89-92` on kit-306.
- **Draft:**
> DIA with limpa: a failed RUV-III covariates (or correction) request no longer lets the correlation step complete the normalisation tab or the differential analysis run on data without the RUV-III factors. The tab stays unfinished and the differential analysis refuses until the RUV-III step succeeds, you choose Skip RUV or you reset the normalisation. The normalisation tab's session export and the Summary's saves (Save Workflow Arguments with the integration input, report, session-state export) refuse too, with a message, and a failure after the RUV-III result is already in the table does not count as a failed request. Before, the correlation step had already completed the tab, so a failed request left the analysis open without the correction (KIT-306, VAL-498). The lipidomics and metabolomics tabs are a separate change.
- **Tells the user:** what a failed RUV-III request now locks on the limpa route.
- **Accuracy note (AUDIT-KIT-306 (e)):** "refuses until the RUV-III step succeeds or you choose Skip RUV": Reset also lifts it; the draft names the reset. "Without the correction" is imprecise in covariates mode (see item 4). The last sentence will need updating once KIT-305 (item 39) is on the same list.

### 42. KIT-286: smaller hand-back from the Q-value step
- **Where:** `NEWS.md:89` on kit-286.
- **Draft:**
> DIA and DIA with limpa: the Q-value filter's hand-back from the worker no longer carries the per-protein table twice (it was returned both as the counts and as the progress summary, and only the summary is used), so a study with long Protein.Ids entries (about 40 characters at 40,000 entries) is no longer stopped by the 8 MiB limit on what one step can hand back; no result changes (KIT-286).
- **Tells the user:** a size problem in a hidden step is fixed and results are unchanged.
- **Accuracy note:** none. Internal vocabulary ("hand-back", "worker", "progress summary"); consider shortening for the audience.

### 43. KIT-286: new size limits and timing
- **Where:** `NEWS.md:90-100` on kit-286 (head e6c5455f4; the timing sentence reworded for VAL-509 so that it names the processor, not the way of launching).
- **Draft:**
> DIA and DIA with limpa: a study is no longer refused above 10,000 protein groups. The limits are now 40,000 different entries in the Protein.Ids column (and 40,000 protein groups in the annotation steps) and 240,000 different peptide sequences, still 10,000 runs. They are the sizes verified on simulated data on Linux (16 GB runners) in 12 runs: "verified" means that every step from the Q-value filter to the protein rollup (IQ, or DPC for DIA with limpa), run in process, took at most 15 minutes and at most 6 GiB above R's start; the later steps at these sizes were shown to finish in a managed session, not timed in process. Not yet tested on Windows, on real DIA-NN reports, or under the desktop worker's memory and time limits. A study above a limit is refused with a sentence that says what is counted and the limit, and nothing from the step is saved. Times at these sizes: with DIA with limpa and the default RUV the covariates step takes about 13 minutes on the faster processor, 18-20 on the slower, either way of running, against the 30-minute limit per managed step (a margin of about 1.5 times on the slower); for DIA the RUV takes about 8.5 minutes on the faster processor, 12-13 on the slower, either way of running; a computer about 1.5 times slower than the slower one could reach the limit in a managed session. The peptide counts are recomputed once, after this change, the next time a step needs them; their values do not change (KIT-286, VAL-456; draft wording for the owner's wording pass).
- **Tells the user:** the new DIA limits, what "verified" means, what is untested, and how long the RUV steps take at those sizes.
- **Accuracy notes (AUDIT-KIT-286-merge M-06, M-07):** the timing now names the processor, as VAL-509 decided. On the slower processor the covariates step also took 1,104 s in process, which is above the 15-minute figure that defines "verified" (that figure covers only the steps up to the rollup); any rewording that drops that scope would be false. M-07: after KIT-301 and KIT-304 "the default RUV" in the timing sentence names the earlier route (the new default is "groups, all features"); the time at 40,000 proteins on the R-level RUV-III-C path for tables with scattered missing values has not been timed. The audit leaves a re-statement or re-measurement to KIT-304's follow-up. The "(draft wording for the owner's wording pass)" tag must be removed.

### 44. KIT-303: differential abundance after RUV correction (opt-in) - may still change
- **Where:** `NEWS.md:89-96` on kit-303-impl (marked "DRAFT, for the owner's wording").
- **Draft:**
> (DRAFT, for the owner's wording; KIT-303) Differential abundance after RUV correction, the opt-in remove-then-test option (legacy), including DIA with limpa in correction mode, where the excess is reduced but not removed and the application steers you to the default covariates mode: the test now accounts for the unwanted factors that were removed from each feature before testing, in its degrees of freedom and in its variance estimate. Before, it treated the corrected values as if nothing had been removed and reported too many differences (in simulations about 8 to 19 of 100 true non-differences with complete data, and more with missing values, at 5 expected, in designs of 6 to 12 samples). With 10 % or more missing values the option still reports about 6 to 7 in 100 of the features that truly do not differ (5 expected); the default, which puts the unwanted factors into the test itself, is better there. Features left with no residual degree of freedom are listed as not tested. Designs with technical replicates are not adjusted (a log note says so). The option is refused when the model has a term besides the groups that RUV did not take into account (for example a batch), with a message that points to the default. Results of earlier analyses are replayed as they were made. Tested on simulated data only.
- **Tells the user:** the opt-in option now allows for the removed factors, how large the excess still is, and when it refuses.
- **Accuracy notes (AUDIT-KIT-303-impl K303I-06, VAL-507):** the draft already carries "reduced but not removed", "and more with missing values" and the steer to the covariates mode. Still open: the phrase "about 6 to 7 in 100 of the features that truly do not differ" is the owner's VAL-499 sentence; in small lipid and metabolite designs the false share among reported features reaches 10.7 to 13 % at 25 % missing, so the phrase must keep "features that truly do not differ" and not be read as the share among reported features. The sentence is also one 150-word run-on; consider splitting. The statement about the script entry points (K303I-07, VAL-508: they now take the adjustment too) is not in this NEWS entry. The refusal pointer holds only when KIT-304 has made the factors-in-model approach the default (see item 25).

---

## Owner decisions (2026-12-02, "thats fine" to "use proposals, rest ok"; ledger VAL-511)

All items not listed below: **ok as drafted** (remove any "(DRAFT ...)" tags when applied).

| Item | Decision |
|---|---|
| 4 | Use the suggested draft ("...so the RUV-III factors are not in the model. ...") |
| 6 | Use the suggested draft ("...so the RUV-III factors are not in the model. ...") |
| 19 | "With the earlier-versions option, a search over control proteins chooses the number of factors and the controls. In covariates mode the factors go into the test and your values are left unchanged; in correction mode they are subtracted from your values before the test." |
| 20 | "The general-purpose choice. In simulation, with unwanted variation tied to the groups at a correlation of 0.3, it had 5.3% false discoveries, close to an analysis given the true unwanted factor, except with 3 samples per group, where it went past the limit. At a correlation of 0.6 it had 6.6% against 4.7%, and 9.4% of simulated data sets had more than 10% false discoveries, against 0.6%. Measured with the fastlimpadpc engine; expected to hold for limpa, not measured there." |
| 21 | "The general-purpose choice. In simulation it matched an analysis given the true unwanted factor (5.2% false discoveries with unwanted variation tied to the groups at a correlation of 0.6), except with 3 samples per group and three unwanted factors, where it reported no differences." |
| 22 | "The figures above come from simulations with up to 25% missing values and 6 or more samples per group." |
| 23, 24 | Dropped (superseded by items 14-17 and 29). |
| 26 | "The test allows for the k unwanted factors removed from each feature. n features were measured in too few samples to be tested after this and are listed as not tested." (k, n filled by the program) |
| 28 | "k proteins were measured in too few samples to be tested after the correction; they are listed as not tested." (both log lines; k filled by the program) |
| 39 | Delete the clause "the DIA with limpa route's optional RUV covariates step is not changed". |
| 41 | Delete the sentence "The lipidomics and metabolomics tabs are a separate change." |
| 42 | "DIA and DIA with limpa: a study with long protein identifiers is no longer stopped by an internal size limit at the Q-value filter; results do not change." |
| 14, 16, 44 | Words ok; the figures are replaced by the post-KIT-303 figures when KIT-303 lands (same sentences, new numbers); the coordinator returns to the owner only if a sentence must change beyond its numbers. |
| 25-29, 41 | Words ok as decided above; if the KIT-303/KIT-306 repairs change a sentence beyond the decided text, it returns to the owner. |
