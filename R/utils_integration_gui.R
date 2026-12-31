# MultiScholaR: Interactive Multi-Omics Analysis
# Copyright (C) 2024-2026 Ignatius Pang, William Klare, and APAF-bioinformatics
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU Lesser General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

# KIT-138, KIT-139: the integration GUI's configuration, its wording table and the helpers its tabs call (the project
# scan, the import request, the sample-matching preview). The model layer is KIT-062's
# (utils_workflow_integration_model.R); nothing here computes beyond reading what it returns. The whole surface sits
# behind the option `MultiScholaR.integration_gui`, on unless set FALSE (KIT-240: INT-003, VAL-209); set FALSE, the home
# page and the app are as they were before KIT-138, byte for byte. The single-omic `validateOmicGuiConfig` does not fit
# (it requires design, qc and da groups); the shell is validated by `validateOmicGuiShell` only (KIT-060 audit section
# 5.3).

#' Whether the integration GUI is offered (KIT-138; the gate in the manner of `MultiScholaR.ruv_design_panel`). KIT-240:
#' on by default, in the function so that every process that loads the package (the entry, the plain launcher's and the
#' systemd controller, `run_app()`) shows it; `options(MultiScholaR.integration_gui = FALSE)` hides it.
#' @return One logical.
#' @noRd
integrationGuiEnabled <- function() {
    isTRUE(getOption("MultiScholaR.integration_gui", TRUE))
}

#' What KIT-151 d's simulations showed for per-feature scaling, in one passage: the Model tab's help (`help_scaling`)
#' and the integration record's Methods sentence (`methods_scaling_feature_zscore`) both end with it, so the two cannot
#' differ (KIT-246; the owner's words, VAL-251 and VAL-293). Numbers recounted from KIT-151 d's z-rows.tsv.
#' @return A character string.
#' @noRd
integrationScalingEvidenceText <- function() {
    paste("In simulations made for this software with 20 samples (two groups of 10), in which about a fifth of the",
        "values were missing, mostly low ones, this scaling recovered closely (a correlation of at least 0.9 with the",
        "true pattern) a pattern carried by a tenth of the features of the two smallest of four data sets, each changed",
        "by about as much as its measurement noise, in 26 rather than 12 of 30 simulated data sets. Without missing",
        "values the difference could not be told from none (29 rather than 26 of 30); with 60 samples the pattern was",
        "recovered closely in 30 of 30 either way.")
}

#' T-3: a note that reports simulations, as what stays in view and what goes under "Details and simulation results".
#' In view: every sentence up to the first that reports a simulation, that one, and every later sentence that reports
#' none. With `visible`, that sentence stands in view instead of any that reports a simulation, and all of those are
#' folded: for a note whose first such sentence holds favourable figures and not the highest false-call rate.
#' @param text One note.
#' @param visible NULL, or the sentence to show in place of the simulations' own.
#' @return `list(shown, rest)`; `rest` is NULL when there is nothing to fold.
#' @noRd
integrationSimulationSplit <- function(text, visible = NULL) {
    sentences <- strsplit(text, "(?<=[.])\\s+(?=[A-Z0-9])", perl = TRUE)[[1L]]
    reports <- grepl("%|simulat|In the same check|it found", sentences)
    first <- which(grepl("simulat", sentences, fixed = TRUE))[1L]
    if (is.na(first)) return(list(shown = text, rest = NULL))
    folded <- reports & if (is.null(visible)) seq_along(sentences) > first else TRUE
    shown <- if (is.null(visible)) sentences[!folded] else
        append(sentences[!folded], visible, after = sum(!folded[seq_len(which(folded)[1L] - 1L)]))
    list(shown = paste(shown, collapse = " "), rest = if (any(folded)) paste(sentences[folded], collapse = " "))
}

#' T-3: an enrichment test's note, split. The "negative correlation counted as zero" and permutation tests show their
#' highest false-call rate.
#' @noRd
integrationEnrichmentNoteSplit <- function(note, test, omic) {
    key <- paste0("enrich_visible_", test, "_", integrationEnrichmentEvidenceKind(omic))
    layout <- integrationLayoutTexts()
    integrationSimulationSplit(note, if (key %in% names(layout)) layout[[key]])
}

#' Every user-facing string of the integration GUI (KIT-138, KIT-139): one table, drafts the user sets the final
#' wording of (docs/qa/workflow-execution/kit/kit-138/wording.md). The RUV approaches' names are the RUV panel's
#' (`omicGuiRuvRecordTexts`), so that one approach reads the same everywhere. `%s`/`%d` are filled in the order the
#' comment beside each entry gives.
#' @return A named character vector.
#' @noRd
integrationGuiTexts <- function() {
    ruv <- omicGuiRuvRecordTexts()
    c(
        # The home page (gate on).
        home_tile_title = "Integration",
        home_tile_text = "Combine two or more omics that you have finished and saved in one project.",
        # The tabs and the stepper.
        tab_import = " Import",
        step_import = "Import",
        tab_alignment = " Sample matching",
        # UX review G3-33: the step bar names the tabs as they are named.
        step_alignment = "Sample matching",
        workflow_label = "Integration",
        # The Import tab.
        import_heading = "Import processed omics",
        import_intro = paste("MultiScholaR looks in this project for the omics saved for integration: press Save",
            "Workflow Arguments on each omic's Summary page. Choose the data sets to combine; two or more omics are needed."),
        # %s: the folder.
        import_folder = "Folder searched: %s",
        import_rescan = "Search again",
        # UX review G3-32. %s: the time of day.
        import_searched = "Last searched at %s.",
        # %d: ready, then not ready.
        import_found = "Omics ready to combine: %d. Not ready: %d.",
        import_none = paste("No omic saved for integration was found in this folder. On each omic's Summary page press",
            "Save Workflow Arguments (for transcriptomics corrected with RUV, press Run RUVIII Export first), then search",
            "again."),
        omics_heading = "Omics found",
        col_omic = "Omic",
        col_data_type = "Data type",
        col_values = "Values",
        col_correction = "Correction for unwanted variation (RUV)",
        col_saved = "Saved",
        col_status = "Status",
        values_corrected = "corrected for unwanted variation",
        values_normalised = "normalised, not corrected",
        # KIT-153: an omic that applied RUV saves both.
        values_both = "normalised, and corrected for unwanted variation (both saved)",
        correction_none = "not applied",
        # %s: the approach.
        correction_design = "applied: %s",
        # %s: the method, then the replicate sets.
        correction_legacy = "applied: the approach of earlier versions (%s; replicate sets: %s)",
        # %s: the number of factors.
        correction_k = "%s factor(s)",
        # %s: the data set, then the number of factors.
        correction_view_applied = "%s: %s factor(s)",
        # %s: the data set.
        correction_view_not_applied = "%s: not applied",
        correction_unknown = "applied (approach not recorded)",
        method_ruviii_c = "RUV-III-C",
        method_ruviii = "RUV-III",
        sets_group = ruv[["sets_group"]],
        sets_technical_replicates = ruv[["sets_technical_replicates"]],
        design_groups_all_features = ruv[["design_groups_all_features"]],
        design_technical_replicates = ruv[["design_technical_replicates"]],
        design_supplied_controls = ruv[["design_supplied_controls"]],
        design_first_pass_nulls = ruv[["design_first_pass_nulls"]],
        design_none = ruv[["design_none"]],
        # %s: the time of saving.
        saved_at = "%s UTC",
        status_ready = "ready",
        status_changed = "changed since it was imported: import again",
        status_not_saved = "not saved for integration: press Save Workflow Arguments on that omic's Summary page",
        status_refused = "cannot be used",
        refused_heading = "Not ready",
        # %s: the omic, then the reason (the check's own message).
        refused_reason = "%s: %s",
        views_heading = "Data sets found",
        col_view = "Data set",
        col_features = "Proteins, genes, lipids or metabolites",
        col_runs = "Runs",
        col_biological_samples = "Biological samples",
        col_groups = "Groups",
        view_choice_label = "Data sets to combine",
        # %s: the data set, the omic; %d: features, biological samples.
        view_choice_item = "%s (%s; %d %s, %d biological samples)",
        import_button = "Import selected data",
        # UX review G1-37: a second import over a confirmed table or a trained model.
        import_again_title = "Import again?",
        import_again_text = paste("This starts a new integration. The confirmed sample table and the trained model are",
            "removed from the app. Files you saved to the project stay."),
        import_again_text_table = paste("This starts a new integration. The confirmed sample table is removed from the app.",
            "Files you saved to the project stay."),
        import_again_yes = "Import again",
        import_again_no = "Keep the current integration",
        # %d: the omics selected.
        import_need_two_omics = "Select data sets from two or more omics; %d selected.",
        # %d: the data sets selected.
        import_need_two_views = "Select two or more data sets; %d selected.",
        import_need_ready = "Only omics marked ready can be imported.",
        # %s: the reason.
        import_refused = "The import was refused: %s",
        # %d: omics, data sets, runs, biological samples.
        import_done = "Imported %d omics: %d data sets, %d runs, %d biological samples.",
        # %s: the reason.
        store_unavailable = "Integration cannot keep its work in this project: %s",
        # The Sample Matching tab.
        align_heading = "Match samples across omics",
        align_intro = paste("Each row is one biological sample, matched across omics by the sample column each omic",
            "saved. Check that every row is one biological sample, then confirm the table."),
        align_not_imported = "Import two or more omics at the Import tab first.",
        align_key_heading = "How samples are matched",
        # %s: the omic, then its column.
        align_key = "%s: by the column %s",
        align_caution = paste("Samples are matched by name: a sample must carry the same name in every omic. A sample",
            "named differently in two omics appears as two rows."),
        # UX review G1-12: what a name is, and where the pairing can be wrong. Above the sample table.
        align_pairing = paste("Samples are paired by their name. Unless you marked technical replicates another way, the name",
            "is the group and the replicate number you gave in each omic's Design tab (KO_1 is KO sample number 1).",
            "The numbers were given separately in each omic, so the same name can still mean two different samples. Compare",
            "the run names in each row before you confirm. The warnings below find only some mistakes: the app cannot detect",
            "every wrong pairing."),
        # %d: samples missing in at least one omic, samples in all.
        pairing_missing = paste("%d of %d biological samples are missing in at least one omic. If an omic numbered its",
            "remaining runs in order after a sample was lost, its later samples are paired with the wrong ones. Check the",
            "run names of that group, row by row."),
        # %s: the omic, then the biological samples.
        pairing_missing_omic = "%s has no run for: %s.",
        pairing_left_out = "Left out because of their sample type. These are not missing runs:",
        pairing_left_out_item = "%s left out %s, marked %s in its design.",
        pairing_left_out_kept_item = paste("%s left out %s, marked %s in its design, but %s still has a run for the same",
            "name. The designs disagree: set the sample type in both designs, then save both Summaries again."),
        pairing_held = paste("A saved input still holds samples that its design marks as pooled, QC, blank or empty.",
            "They are still in the imported data; nothing has been removed. Save that omic's Summary again, then import",
            "again:"),
        pairing_held_item = "%s holds %s.",
        pairing_run_name = paste("The same run name stands in different rows in two omics, so these names and the pairing",
            "disagree. Correct the pairing with the match table below, or in the omic's Design tab."),
        # %s: the run, the omic, its row, the other omic, its row.
        pairing_run_name_item = "Run %s: %s has it as %s, %s has it as %s.",
        # %s: the spellings of one group.
        pairing_group_spelling = paste("Is this one group spelled two ways? These names differ only in capitals, spaces or",
            "punctuation, and at least one of them has no run in some omic. They are counted as different groups. If they",
            "are one group, give it one spelling in every omic:"),
        pairing_more = "and %d more (see the table).",
        # UX review G1-12: on every omic's Design Matrix tab.
        design_pairing_note = paste("If you will combine this omic with others, give the same biological sample the same",
            "group and replicate number in every omic."),
        align_rules_heading = "What happens before the model",
        # KIT-240 (VAL-221 (4)): the matching rules' decisions, named (draft wording, docs/qa/.../kit-240/wording.md).
        # KIT-445 item 2 (DRAFT, the owner sets the final wording): no internal ids on screen.
        align_provisional = paste("The averaging of runs of the same sample, the removal of internal standards and the handling",
            "of missing samples follow fixed rules of the app. The analysis record lists them."),
        # %d: all biological samples, those measured in every data set.
        fact_samples = "%d biological samples in all; %d measured in every data set.",
        # %d: samples missing from at least one data set.
        fact_missing_keep_missing = paste("%d biological samples are missing from at least one data set; they are kept,",
            "with that data set's values missing."),
        fact_missing_drop_incomplete = "%d biological samples missing from at least one data set are left out.",
        # %s: the data set; %d: runs, biological samples, samples measured more than once.
        fact_replicates_average = paste("%s: %d runs from %d biological samples; the runs of the %d samples measured more",
            "than once are averaged."),
        # %s: the data set; %d: runs. Every biological sample measured once.
        fact_replicates_single = "%s: %d runs, one per biological sample; nothing to average.",
        # %s: the data set; %d: internal standards.
        fact_standards_drop = "%s: %d internal standards removed.",
        fact_standards_keep = "%s: %d internal standards kept.",
        # %s: the data set; %d: features left out, the fewest biological samples a feature needs, the samples kept.
        fact_sparse_one = "%s: 1 feature measured in fewer than %d of the %d biological samples is left out.",
        fact_sparse = "%s: %d features measured in fewer than %d of the %d biological samples are left out.",
        # %d: samples in every data set, the threshold.
        few_samples = paste("Only %d biological samples are measured in every data set (fewer than %d). A factor model",
            "needs more samples; its results may be unstable."),
        # DRAFT WORDING FOR THE OWNER (VAL-1214). %d: factors asked for, biological samples in the model, the most factors
        # MOFA2 advises for that many samples.
        factors_many_for_samples = paste("You asked for %d factors, but only %d biological samples enter the model.",
            "MOFA2 warns that this is too many factors for so few samples: it advises no more than about %d. You can",
            "still train the model; the later factors may not be supported by the data."),
        view_table_heading = "Data sets",
        col_standards_removed = "Internal standards removed",
        col_sparse = "Features left out (measured in too few samples)",
        col_features_used = "Features used",
        sample_table_heading = "Biological samples",
        col_sample = "Biological sample",
        col_group = "Group",
        col_batch = "Declared batch", # DRAFT WORDING (VAL-1206)
        col_views_present = "Data sets measured",
        cell_missing = "missing",
        cell_left_out = "left out (%s)",
        confirm_button = "Confirm this sample table",
        # %s: the time, then the file.
        confirmed = "Sample table confirmed at %s and saved to %s.",
        not_confirmed = "Not confirmed yet.",
        # %s: the reason.
        align_refused = "The samples cannot be matched: %s",
        # %s: the data sets.
        refuse_no_shared = "These data sets share no biological sample (%s). Check that each omic names its samples the same way.",
        # %d: the data sets selected.
        refuse_too_few_views = "Two or more data sets are needed; %d selected.",
        # KIT-140: the check's own message is shown under "Technical detail", not in the sentence.
        refuse_changed = "A data set has changed since it was imported. Import the data again at the Import tab.",
        # KIT-140: the refusals in plain words, by the refusal's condition class (`integrationRefusalText`); the check's
        # own message is kept under a collapsed "Technical detail" line.
        technical_detail = "Technical detail",
        refusal_input_invalid = paste("This omic's saved files cannot be used as they are: they are incomplete, or were",
            "changed after they were saved. Save the omic again at its Summary tab, then search again."),
        refusal_input_stale = "A data set has changed since it was imported. Import the data again at the Import tab.",
        refusal_input_duplicate = paste("Two inputs are of the same omic, or two data sets have the same name. Keep one",
            "input per omic."),
        refusal_too_few_omics = "Two or more omics are needed.",
        refusal_too_few_views = "Two or more data sets are needed.",
        refusal_inputs_missing = "Nothing is imported yet. Import two or more omics at the Import tab first.",
        refusal_no_shared = paste("The data sets share no biological sample. Check that each omic names its samples the",
            "same way."),
        refusal_group_conflict = paste("A biological sample is in different groups in different omics. Check the groups",
            "in each omic's design."),
        refusal_view_empty = "A data set has no feature measured in two or more samples, so nothing of it is left for the model.",
        # KIT-153.
        refusal_input_matrix_unavailable = paste("The corrected values were chosen, but at least one data set in the model",
            "has none: its omic did not apply the correction for unwanted variation (RUV). Choose the normalised values, or",
            "leave that data set out."),
        refusal_parameters_invalid = "A model setting is not valid. Check the values entered.",
        refusal_mofa_unavailable = paste("The model cannot be trained on this computer: the MOFA2 software, or the Python",
            "it uses, is not installed."),
        refusal_other = "This step could not be completed; the technical detail below says why.",
        # The Model tab (KIT-140).
        tab_model = " Model",
        step_model = "Model",
        model_heading = "Train the factor model (MOFA2)",
        model_intro = paste("MOFA2 looks for a small number of factors that explain the variation the data sets share.",
            "Check the settings, then train the model."),
        model_not_confirmed = "Confirm the sample table at the Sample matching tab first.",
        readiness_heading = "Software check",
        readiness_ok = "MOFA2 and the Python it uses are installed: the model can be trained on this computer.",
        readiness_recheck = "Check again",
        # KIT-240: the piece the software check found missing (`integrationMofaCapability()$missing`), and how to get it.
        readiness_missing_mofa2 = paste("The model cannot be trained on this computer: the R package MOFA2 is not installed.",
            "The MultiScholaR installers include it. From R, install it with BiocManager::install(\"MOFA2\"), then press",
            "Check again."),
        readiness_missing_reticulate = paste("The model cannot be trained on this computer: the R package reticulate, which",
            "MOFA2 uses to run Python, is not installed. From R, install it with install.packages(\"reticulate\"), then",
            "press Check again."),
        readiness_missing_mofapy2 = paste("The model cannot be trained on this computer: no Python with the module mofapy2",
            "was found. The MultiScholaR installers include one. From R: install into a Python the mofapy2 version your MOFA2",
            "asks for (0.7.3 for MOFA2 1.22.0), for example pip install mofapy2==0.7.3; close MultiScholaR and R; set the",
            "environment variable RETICULATE_PYTHON to that Python; then start R and MultiScholaR again."),
        settings_heading = "Model settings",
        settings_matching_heading = "Set by the confirmed sample table",
        # KIT-240 (VAL-221 (4)): every default is a recorded decision; the mark below is for a default that still waits.
        # KIT-445 item 2 (DRAFT).
        settings_provisional = paste("These are the app's standard settings. A value you change is recorded in the analysis",
            "record as set by you."),
        # KIT-240 (R1-04, R1-07): shown beside a setting whose default awaits the owner's decision (none today; KIT-267).
        mark_provisional = "default not yet confirmed",
        # KIT-267 (VAL-310): shown beside the three Enrichment organism settings, whose default is human.
        mark_organism = "human; change for other species",
        # KIT-445 item 2 (DRAFT): the tag beside a setting at its standard value (was "decided").
        mark_decided = "standard",
        # %s: the label, then the value in words.
        setting_fixed = "%s: %s",
        # %s: the setting's label.
        setting_not_whole = "%s: enter a whole number.",
        # KIT-152. %s: the setting's label.
        setting_not_number = "%s: enter a number.",
        # The settings, by the parameter's name (`param_<name>`, `help_<name>`, `choice_<name>_<value>`). A setting
        # without an entry here shows its name: a parameter added to the table appears with no edit to the tab.
        # KIT-153 (INT-23): which values each data set enters the model with; the numbers are the simulation of
        # docs/qa/workflow-execution/kit/kit-151d/ruv-results.md (branch run-mofa-evidence-k151d).
        param_input_matrix = "Values each data set enters the model with",
        choice_input_matrix_uncorrected = "normalised values, before correction for unwanted variation (RUV)",
        choice_input_matrix_ruv_corrected = "values corrected for unwanted variation (RUV)",
        help_input_matrix = paste("The normalised values keep biological differences between samples of the same group,",
            "which the correction can remove: in a simulation, the default correction removed a biological pattern shared",
            "by two omics that varied within the groups (found in 0 of 30 data sets after correction, 30 of 30 before).",
            "The corrected values protect comparisons between groups when unwanted variation is correlated with the",
            "groups: with 20 samples and unwanted variation correlated 0.6 with the groups, the factor for the groups was",
            "found in 6 of 30 data sets before correction and 30 of 30 after. The corrected values can be chosen only when",
            "every data set in the model has them."),
        param_technical_replicates = "Runs of the same biological sample",
        choice_technical_replicates_average = "averaged",
        param_internal_standards = "Internal standards",
        choice_internal_standards_drop = "removed",
        choice_internal_standards_keep = "kept",
        param_missing_samples = "Samples missing from a data set",
        choice_missing_samples_keep_missing = "kept, with that data set's values missing",
        choice_missing_samples_drop_incomplete = "left out",
        param_feature_selection = "Features used from each data set",
        choice_feature_selection_variance_above_trend = paste("the features that vary most for their abundance (variance",
            "above the trend of variance with mean abundance)"),
        choice_feature_selection_top_variance = "the most variable features (variance alone)",
        choice_feature_selection_none = "all features",
        help_feature_selection = paste("Selecting the same number of features from each data set keeps a large data set",
            "from outweighing the small ones. Less abundant features are often noisier; ranking by variance above the",
            "trend keeps that noise from filling the selection."),
        param_features_per_view = "Number of features kept per data set",
        help_features_per_view = paste("A data set with more features keeps this many; a smaller data set keeps all of",
            "its features. Not used when all features are used."),
        param_min_observed_fraction = "Share of biological samples a feature must be measured in",
        help_min_observed_fraction = paste("Features measured in fewer biological samples are left out before the",
            "selection (0.5: at least half of them, and never fewer than two). Not used when all features are used."),
        param_scaling = "Scaling of each feature",
        choice_scaling_none = "none: the values as saved",
        choice_scaling_feature_zscore = "each feature scaled to mean 0 and standard deviation 1",
        # KIT-151 (INT-24). KIT-239: the simulated pattern's size and the condition in numbers (KIT-151 d, z-summary.tsv:
        # F2 |r| >= 0.9 in 26 against 12 of 30 with missing values, 29 against 26 without, 30 of 30 at 60 samples). The
        # last sentence decided by the owner (VAL-251). KIT-246 (VAL-293): the evidence passage is shared with the
        # Methods paragraph (`integrationScalingEvidenceText`).
        help_convergence_mode = "How small the change between two training steps must be before training stops. Slow is the most exact, fast for a first look.",
        help_factors_shown = "The factors shown in the tables and figures.",
        help_top_features = "How many features are listed for each factor and data set.",
        help_weight_scale = "How the weights are shown.",
        help_design_covariate = "The column of the sample table that the factors are compared with.",
        help_p_adjust_method = "How the p-values are corrected for testing several factors.",
        help_figure_format = "The file type of the saved figures.",
        help_figure_width = "The width of the saved figures, in inches.",
        help_figure_height = "The height of the saved figures, in inches.",
        help_figure_dpi = "Dots per inch of the saved PNG figures.",
        help_umap = "Draws a map that places samples with similar factor values near each other.",
        help_tsne = "Draws a second kind of map of the samples, from the same factor values.",
        help_scaling = paste("Each selected feature is scaled to mean 0 and standard deviation 1, after the features are",
            "chosen (the choice uses the values as saved).", integrationScalingEvidenceText()),
        # KIT-151 (audit SCI-12): what scale_views does. KIT-348 (E8): its last sentence, a DRAFT for the owner.
        param_scale_views = "Divide each data set by its overall standard deviation",
        help_scale_views = paste("Each data set is divided by one number, the standard deviation of all its values, so that",
            "data sets measured on different scales become comparable. It does not balance data sets with different",
            "numbers of features; the feature selection does that. It makes almost no difference when each feature is",
            "scaled to mean 0 and standard deviation 1 (the default): each data set's overall standard deviation is then",
            "already close to 1."),
        param_center_groups = "Centre each feature on its mean",
        help_center_groups = paste("Required unless each feature is scaled to mean 0 and standard deviation 1, which",
            "centres it already."),
        param_num_factors = "Number of factors",
        # KIT-349 (VAL-853, S4; DRAFT). %s: the lowest log2 counts per million, then the share in words.
        param_min_expression = "Lowest expression of a gene in the transcriptomics data",
        choice_min_expression_rna_log2cpm = paste("genes are used only when their log2 counts per million reach 2 (4 counts per",
            "million) in at least as many samples as the smallest group has"),
        choice_min_expression_none = "all genes",
        help_min_expression = paste("Genes with very few reads are noisy, and choosing the genes that vary most favours them.",
            "This rule leaves out the genes with too few reads before the genes are chosen. The cut-off was calibrated on",
            "bacterial RNA data and is used for every organism."),
        # KIT-349 (VAL-855, S6; DRAFT).
        param_remove_before_training = "Remove before training",
        choice_remove_before_training_none = "nothing",
        choice_remove_before_training_group_means = "the average of each group, from every feature",
        choice_remove_before_training_group_means_and_batch = paste("the average of each group and the batch you declared,",
            "from every feature"),
        help_remove_before_training = paste("With two groups, the first factor is often the difference between them.",
            "Removing the group averages (and the declared batch) before training lets the model look for patterns shared",
            "between the data sets inside the groups. The factors are then no longer related to the groups by construction,",
            "so the test against the groups is not informative. Off by default."),
        # KIT-349 (VAL-864; DRAFT).
        param_support_check = "Check which factors the data support",
        # KIT-404 (DRAFT, VAL-917; owner sets wording); counts of the KIT-403 counted run 49223274712 (VAL-954), except "13 of 24" (a third; KIT-366, not re-counted).
        help_support_check = paste("Trains the model again with part of the study left out each time (one sample or batch at a",
            "time, or a tenth of the samples for a larger study) and marks the factors that change. If every sample has a",
            "batch (for example a preparation day), the check can leave out one whole batch at a time instead of one sample;",
            "that is a harder and more useful test, and a factor that exists in one batch only will fail it. Batches are used",
            "only when there are at least four, none holds more than a quarter of the samples, and every group still has at",
            "least two samples whichever batch is removed. Otherwise one sample is left out at a time.",
            "The quarter is a working limit. In simulated studies of 12 samples a real pattern that the model had found",
            "passed the batch test in 70 of 86 studies when each batch held a quarter of the samples, and in 13 of 24 when",
            "each held a third. With 12 samples a real pattern failed the batch test in 16 of 86 studies and the",
            "single-sample test in 6 of 86, and studies of fewer than 12 samples were not examined.",
            "Passing this check does not show that a factor is real: in simulated studies with no real pattern, leaving out",
            "single samples (or a tenth of the samples) still marked a factor as supported in 193 of 300 studies, and leaving",
            "out whole batches in 14 of 300.",
            "This adds up to 24 more",
            "trainings of the model, so a large study takes longer; untick it to skip the check. The factors are then shown",
            "as not assessed."),
        param_convergence_mode = "How closely training must settle before it stops",
        choice_convergence_mode_fast = "fast",
        choice_convergence_mode_medium = "medium",
        choice_convergence_mode_slow = "slow (the closest)",
        param_maxiter = "Maximum number of training rounds",
        help_maxiter = paste("Training stops by its convergence rule or at this limit, whichever comes first; the result",
            "says which."),
        param_seed = "Random seed",
        # KIT-151 (INT-17): what the seed promises, and what it does not.
        help_seed = paste("On the same computer and software, the same data, settings and seed give the same model. On",
            "another computer the model usually agrees to about 12 decimal places, but a factor near the limit of what",
            "the data can show can come out differently."),
        param_training_seeds = "Number of models trained (one per seed)",
        help_training_seeds = paste("The models are trained from the seed above and the next whole numbers. The results",
            "shown are the first model's; how well each factor agrees across the models is shown with the results. More",
            "models take longer to train."),
        param_precision = "Numeric precision",
        choice_precision_double = "double: the most exact (the chosen setting)",
        choice_precision_single = "single: less memory for very large studies",
        help_precision = paste("Double precision is the chosen setting: on the same computer and software it gives the",
            "same model every time, and on another computer it usually agrees to about 12 decimal places. Single",
            "precision uses less memory for very large studies, but the model differs more from one computer to another."),
        run_button = "Train the model",
        run_working = "Training the model. This can take several minutes.",
        # UX review G4-18 (DRAFT, the owner sets the final wording).
        cancel_button = "Cancel training",
        # Summary of the factors on the Results tab (DRAFT, the owner sets the final wording). %s: the data set.
        summary_heading = "Summary of the factors",
        summary_intro = paste("For each factor: the percentage of its values' variation that lies between the groups, with the",
            "adjusted p-value of that difference, and the percentage of each data set's variance that the factor explains."),
        col_view_share = "Explained in %s (%%)",
        run_cancelled = "Training was cancelled. Nothing from that training was kept.",
        # %s: the reason.
        run_refused = "The model was not trained. %s",
        run_none = "No model trained yet.",
        # %s: the time.
        run_done = "Model trained at %s.",
        run_reused = "These data and settings were trained before; the saved model is shown.",
        run_settings_changed = "The settings have changed since this model was trained. Train again to apply them.",
        # %d: models trained since the import.
        run_count = "Models trained since the import: %d. The latest is shown.",
        result_heading = "The trained model",
        # %d: rounds, then the limit. KIT-151 (INT-15): said only when training stopped by its convergence rule.
        result_converged = "Training settled after %d rounds: it stopped by its convergence rule (the limit was %d rounds).",
        # %d: the limit.
        result_not_converged = paste("Training did not settle: it stopped at the limit of %d rounds before its",
            "convergence rule was met. Allow more rounds, then train again."),
        # %d: factors kept, factors asked for.
        result_factors = "Factors in the model: %d (asked for: %d).",
        # %d: biological samples, those measured in every data set.
        result_samples = "Biological samples in the model: %d; measured in every data set: %d.",
        # KIT-151 (audit SCI-12): variance explained refers to the features given to the model.
        result_variance_heading = "Variance explained in each data set's selected features (all factors together)",
        col_variance = "Variance explained in the selected features (%)",
        col_model_features = "Features in the model",
        # %s: the checksum.
        result_saved = "The model file's SHA-256 checksum is %s.",
        # KIT-063 item A: correcting the sample match with an edited table (Sample Matching tab).
        match_heading = "Correct the match (optional)",
        match_intro = paste("If two omics name the same biological sample differently, download the sample table, change",
            "the biological_sample column so that each run names its biological sample, and upload the edited table. Runs",
            "you leave unchanged keep the name their omic saved. The new match is shown above before you confirm it."),
        match_download = "Download the sample table",
        match_upload = "Upload the edited table (tab-separated)",
        match_clear = "Use the names as saved",
        match_active = "Your uploaded table is in use.",
        # %d: runs.
        match_changed = "Your table gives %d runs a different biological sample.",
        match_unchanged = "Your table gives no run a different biological sample; samples are matched as saved.",
        # %d: rows.
        match_unknown_omics = "%d rows name an omic that is not imported; they are ignored.",
        match_unknown_runs = "%d rows name a run that is not in the data; they are ignored.",
        match_unknown_names = "%d rows name a sample name that is not in the data; they are ignored.",
        match_rows_empty = "%d rows name neither a run nor a sample name; they are ignored.",
        # %s: the reason.
        match_refused = "The uploaded table cannot be used. %s",
        # Audit M2. %s: the names.
        match_guessed = paste("The file is not Unicode, so it was read as Windows text. Check that these names are spelled",
            "correctly before you confirm: %s."),
        # Audit M3. %s: the button's label.
        match_unconfirmed = "This table is not confirmed yet. Press '%s' to use it.",
        # UX review G2-11.
        match_not_text = paste("This is not a plain text table. In Excel choose Save As, then 'Text (Tab delimited) (*.txt)',",
            "and upload that file."),
        # %s: the file, then the button's label.
        design_not_saved = paste("The sample table could not be saved. Close %s if it is open in another program, then press",
            "'%s' again."),
        refusal_sample_match_invalid = paste("Check that the table has the columns omic, run and biological_sample, that",
            "every run listed has a biological sample, and that each run appears only once."),
        # %d: runs (Model tab, the settings the confirmed table fixed).
        setting_sample_match = "Sample match: your uploaded table, which gives %d runs a different biological sample",
        # KIT-063: the Results tab.
        tab_results = " Results",
        step_results = "Results",
        results_heading = "Results of the factor model",
        results_intro = paste("What the trained model found: how much of the variation of each data set's selected",
            "features each factor explains,",
            "how the factors relate to the groups, which features weigh most on each factor, and how the factors relate to",
            "each other."),
        results_not_trained = "Train a model at the Model tab first.",
        # %s: the time the model was trained.
        results_model = "Results of the model trained at %s.",
        # %s: the reason.
        results_refused = "The results cannot be shown. %s",
        # KIT-445 item 2 (DRAFT).
        results_provisional = paste("These are the app's standard settings. A value you change is recorded in the analysis",
            "record as set by you."),
        advisories_heading = "Notes from the model",
        # %s: the factors (Factor1, Factor2).
        # KIT-348 (E3, E7); DRAFT wording for the owner. %s: the factors; %s: where (`advisory_in_data_sets`).
        advisory_in_data_sets = "the data set(s) %s",
        advisory_in_a_data_set = "at least one data set",
        advisory_overall_level = paste("%s rises and falls with each sample's overall level in %s. Such a factor often",
            "reflects differences in overall level between samples, for example from normalisation, rather than biology.",
            "Read it with care."),
        advisory_overall_level_group = paste("%s rises and falls with each sample's overall level in %s, and most of this factor's",
            "variation lies between the groups of your design (%s). Here the overall level may itself differ between the groups,",
            "so this does not by itself mean that the factor is not biological. Read it with care."),
        # %s: the warning's text (from the preparation or the training of the model).
        advisory_other = "MOFA2 gave this warning while preparing or training the model: %s",
        variance_heading = "Variance explained",
        variance_intro = paste("The percentage of the variation of each data set's selected features (the features given",
            "to the model, not all features measured) that each factor explains. A factor that explains variation in data",
            "sets of different omics is shared across those omics; one that explains variation in only one data set is",
            "specific to it. Two data sets of one omic (for example positive and negative mode) measure related",
            "molecules, so a factor active in both is not by itself shared across omics."),
        # KIT-348 (E8); DRAFT wording for the owner.
        variance_not_additive = paste("Each factor's share is worked out on its own, so the shares of the factors in one",
            "data set do not add up to the total for that data set: factors that overlap can add up to more, and the",
            "total is the one to quote."),
        variance_total_heading = "All factors together, per data set (its selected features)",
        # KIT-151 (INT-14): each factor's agreement across the training seeds.
        # KIT-348: renamed heading, DRAFT wording for the owner.
        stability_heading = "Agreement of each factor across training seeds",
        # %d: models; %s: the seeds; %d: the seed of the results shown.
        stability_intro = paste("The model was trained %d times, each from a different random seed (%s); the results",
            "shown are those of seed %d. For each factor: its agreement with the most similar factor of each other model,",
            "that is the correlation of the two factors' values across the biological samples (sign ignored), each factor",
            "paired with one factor only, the most similar pair first."),
        # KIT-348 (E4); DRAFT wording for the owner. %s: the lowest agreement over all factors and models.
        stability_identical = paste("MOFA2 starts its training from a principal component analysis of the data, not from",
            "random values, so every seed gave the identical model (the lowest agreement of any factor was %s). Agreement",
            "across seeds is therefore not a measure of how stable the factors are, and it does not show that a factor is",
            "supported by the samples."),
        stability_differs = paste("Agreement across seeds shows only whether training reaches the same solution from",
            "different starting points. It does not show that a factor is supported by the samples: another sample set",
            "could give other factors."),
        stability_single = paste("The model was trained from one seed only, so the agreement of the factors across seeds",
            "was not measured."),
        # KIT-240 (VAL-221 (1)). %d: the rank, the seeds; %s: the distance below the highest final ELBO, the range of the
        # final ELBOs (both in ELBO units).
        stability_elbo_rank = paste("By the final value of MOFA2's training objective (the ELBO, a lower bound on the model",
            "evidence; higher is better), the model shown ranks %d of %d: %s below the highest. The final values of all seeds",
            "span %s."),
        # r1.5 (owner's decision VAL-252): the basis of the rank, from two observed facts: KIT-151c (n20weak cap1000 slow,
        # run-mofa-evidence-k151c seed-rows.tsv: five seeds span 0.0146, seed 1 ranks 5 of 5) and KIT-062
        # (mofa-reproducibility-diagnose.json: one solution, matched factors r = 0.999998, 186 and 191 rounds, 0.676 apart).
        stability_elbo_slack = paste("Training stops by a rule, not at an exact optimum, so a small difference in the final",
            "value can come from where training stopped rather than from a better solution: one model trained twice in",
            "single precision (not the shipped setting) on two processors, its factors correlated 0.999998, ended 0.68",
            "apart when one run stopped five rounds later, and in a simulation with 20 samples and slow training five",
            "seeds' final values spanned 0.015, with the declared seed ranked 5 of 5."),
        stability_limit = paste("The table describes only the factors of the model shown: a factor that other seeds find",
            "but this model lacks is not listed."),
        col_agreement_lowest = "Lowest agreement across seeds",
        col_agreement_median = "Median agreement across seeds",
        col_factor = "Factor",
        association_heading = "Factors and the groups",
        # KIT-348 (DRAFT, VAL-910/VAL-911). %s: the adjustment's name.
        association_intro = paste("For each factor: the share of its variation that lies between the groups (one-way",
            "analysis of variance of the factor's values on the group), the test's p-value, and the p-value adjusted for",
            "all the factors of the model, whichever are shown (%s).",
            "100%% means all samples of a group have the same value; 0%% means the groups have the same average. In a small",
            "study this share is too high on average even when the groups do not differ (about 20%% for 3 against 3",
            "samples), so the next column gives it adjusted for the number of samples and groups."),
        # DRAFT WORDING (VAL-1206; the owner sets the final wording). One line under the adjusted share.
        association_adjusted_negative = paste("An adjusted share can be below zero: the adjustment takes off the share that chance",
            "alone would give, so a value at or below zero means the groups explain no more than chance would."),
        padjust_BH = "Benjamini-Hochberg",
        padjust_holm = "Holm",
        padjust_bonferroni = "Bonferroni",
        padjust_none = "not adjusted",
        claim_heading = "How to read this",
        claim_descriptive = paste("The factors were found without using the groups. How they relate to the groups describes",
            "the model; it is not a test of the experiment."),
        # %s: the data sets.
        claim_group_corrected = paste("In %s, unwanted variation was removed with the groups as replicate sets, which keeps",
            "the differences between groups by construction. Factors can then separate the groups more than the data",
            "alone would, so no p-value is given for the groups."),
        # KIT-153: the model used the normalised values before correction.
        claim_uncorrected = paste("The data sets entered the model before correction for unwanted variation (RUV). Unwanted",
            "variation that is correlated with the groups has not been removed, so it can make a factor follow the groups;",
            "read the p-values with that in mind."),
        # %s: the omic, then its correction in words.
        claim_correction = "%s: correction for unwanted variation %s",
        # KIT-239 (INT-28): the limitations of the model, on the Results tab after the notes from the model and in the
        # integration report after its Methods draft (`integrationLimitationsText`). The `limits_fixed_*` sentences hold
        # for every run; the others are filled from the model's sample table or the record. Sources of every number:
        # docs/qa/workflow-execution/kit/kit-239/wording.md.
        limits_heading = "Limitations of this model",
        limits_lead = "Read these before drawing conclusions from the factors.",
        # %d: the biological samples in the model, then those measured in every data set.
        limits_samples = "This model has %d biological samples; %d of them are measured in every data set.",
        limits_fixed_samples = paste("How small a pattern the model can find depends on the number of samples. In",
            "simulations made for this software with 20 samples (two groups of 10), a pattern carried only by the two",
            "smallest of four data sets, in a tenth of their features, each changed by about two-thirds of its measurement",
            "noise, was recovered closely (a correlation of at least 0.9 with the true pattern) in at most 2 of 10",
            "simulated data sets, whichever setting was tried; the settings tried did not include this software's current",
            "default feature selection. With 60 samples and the slow training this software uses, the same pattern was",
            "recovered in 7 to 10 of 10, and with this software's default settings a pattern as large as the noise was",
            "recovered in 26 to 29 of 30 simulated data sets with 20 samples. MOFA2's documentation says that factor models",
            "are useful only with large numbers of samples, at least more than 15. A pattern this model does not show may",
            "still be in the data: treat the factors as descriptive."),
        # %d: the biological samples missing from at least one data set, then the biological samples in the model.
        limits_missing_samples = paste("Biological samples missing from at least one data set: %d of %d; the model",
            "leaves those values out."),
        limits_fixed_missing = paste("Where a value is missing, the model leaves it out (MOFA2 does not impute it), which",
            "assumes that whether a value is missing does not depend on the value itself (missing at random). Values",
            "missing because they were too low to measure are not modelled as such, so the model's estimates for",
            "low-abundance features can be biased. MOFA2 fills missing values with each feature's mean only to compute",
            "where training starts."),
        # %s: the data set; %d: its biological samples with two or more runs, its biological samples, the most runs of
        # one biological sample.
        limits_averaged_item = "%s: the runs of %d of its %d biological samples were averaged (at most %d runs for one sample).",
        limits_averaged_none = "No biological sample has more than one run in any data set, so no runs were averaged.",
        # Said only when runs were averaged.
        limits_fixed_averaged = paste("Each average uses only the runs in which the value was measured. When a value is",
            "missing from some of a sample's runs because it was too low to measure, the average of the other runs is too",
            "high; this affects low-abundance features most."),
        limits_fixed_model = paste("The model treats all samples as one group (the groups are not given to it, and MOFA2's",
            "option for several groups of samples is not used), assumes normally distributed (Gaussian) variation in every",
            "data set, and takes one input per omic (one input can hold several data sets, such as positive and negative",
            "ion mode). The integration fills in no missing value itself; values that an omic's own workflow estimated",
            "before saving are treated as measured."),
        limits_fixed_check = paste("Given the settings of the analysis script it was adapted from, this software trains the",
            "identical model; this was checked on simulated data only, because the script's own data were not available.",
            "The check is about the software, not about any biological result, and this software's default settings",
            "differ from the script's. The defaults for the input matrix, the feature selection, the scaling and the",
            "convergence rule were chosen from simulations of one design, not from real data; the number of factors comes",
            "from the analysis script."),
        # The Results tab (it comes before the Enrichment tab).
        limits_fixed_services = paste("Enrichment, at the Enrichment tab, needs external services: STRING, queried over the",
            "internet (by default its version 12.5), for proteins and genes, and tables downloaded from KEGG or Reactome",
            "for metabolites and lipids. Its results depend on the release used, which is recorded with each result."),
        # The report. %s: the databases and releases the analysis's enrichment used.
        limits_services_report = paste("The enrichment in this analysis used %s; its results depend on the release of",
            "each external database named."),
        limits_services_none = "No enrichment was run in this analysis.",
        # The report, when the record's integration block cannot be read.
        limits_not_computed = "This analysis's own numbers could not be read from its record.",
        # The Model tab, after training.
        # UX review G1-23. %s: the button's label.
        enrich_saved_stale = "These files are for the earlier sample table.",
        model_stale = paste("The sample table has changed since this model was trained. These results are for the earlier",
            "table. Press '%s' again."),
        model_limits_pointer = "Read the limitations of this model on the Results tab before drawing conclusions from it.",
        col_samples_tested = "Samples",
        # KIT-348 (E5); DRAFT wording for the owner.
        col_views_missing = "Data sets without this sample",
        col_samples_lacking = "Samples missing a data set",
        col_share_lacking = "Largest share of the factor in data sets a sample lacks (%)",
        plot_view_present = "measured in every data set",
        plot_view_missing = "missing from a data set (its value comes from the other data sets)",
        col_groups_n = "Groups",
        col_group_r2 = "Variation between groups (%)",
        # VAL-910 / VAL-912 (owner 2026-12-14; DRAFT wording).
        col_group_r2_adjusted = "Variation between groups, adjusted for the number of samples and groups (%)",
        col_rank_share_max = "Largest possible rank-based share for this design (%)",
        col_f = "F",
        col_df = "Degrees of freedom",
        col_p = "p-value",
        col_p_adjusted = "Adjusted p-value",
        # KIT-151 (plan item E): the Kruskal-Wallis columns. KIT-348 (DRAFT, VAL-910/VAL-911): col_epsilon2 relabelled.
        col_epsilon2 = "Rank-based share (%)",
        col_h = "Kruskal-Wallis H",
        # KIT-349 (VAL-852, S3; DRAFT).
        col_permutations = "Arrangements compared",
        col_p_floor = "Smallest possible p-value",
        # KIT-443 (PRE-2, VAL-1076, VAL-1085; DRAFT: the owner sets the wording). %s in the intro: the adjustment's name.
        pairing_heading = "Factors and the pairing",
        pairing_intro = paste("Where the samples were declared in pairs (a batch column), each factor against the pairs. The p-value",
            "comes from comparing the factor's share of variation between the pairs with the same share for every way of re-pairing the",
            "samples inside each group (a sample always stays in its own group); all the arrangements are compared, never a random",
            "sample of them. The p-value is adjusted for all the factors of the model (%s). The first share is the part of all the",
            "factor's variation that lies between the pairs; the second is the part of the variation left after the differences between the",
            "groups that lies between the pairs, and the third is that second share adjusted for the numbers of samples, pairs and groups.",
            "'Arrangements compared' and 'Smallest possible p-value' say how many arrangements were compared and the smallest p-value",
            "this comparison can give. The factor with the smallest adjusted p-value is named as the pairing factor only if that value is",
            "0.05 or less (a tie goes to the larger second share)."),
        col_batches_n = "Pairs",
        col_pair_r2 = "Variation between pairs, of all variation (%)",
        col_pair_within = "Variation between pairs, of the variation within groups (%)",
        col_pair_within_adjusted = "Within-group share, adjusted (%)",
        col_pairing_named = "Named as pairing factor",
        cell_pairing_named = "yes",
        cell_pairing_cannot_test = "not tested (see the reason above)",
        pairing_batch_not_alike = paste("Pairing was not tested, because the batch is missing for some runs, has only one value,",
            "or differs between the runs of one sample."),
        pairing_removed_before_training = paste("The declared batch was removed before training, so the factors cannot show it;",
            "no p-value is given."),
        # %s: the adjustment's name.
        association_intro_permutation = paste("For each factor: the share of its variation that lies between the groups (R-squared),",
            "and a p-value from comparing it with the same share for every other way of giving the samples to groups of",
            "the same sizes (or, for a larger study, 10,000 random ways). The last two columns say how many arrangements",
            "were compared and the smallest p-value that this comparison can give (with random arrangements, about",
            "1 in 10,000), so a p-value cannot look smaller than the design allows. The p-value is adjusted for all the",
            "factors of the model, whichever are shown (%s). In a small study the share is too high on average even when",
            "the groups do not differ (about 20%% for 3 against 3 samples), so the next column gives it adjusted for the",
            "number of samples and groups."),
        # KIT-349 (VAL-850, VAL-851, VAL-860 to VAL-862, S1, S2; DRAFT).
        support_heading = "Which factors the data support",
        # %d: refits; %s: what was left out (see support_left_out_*); %d: the largest share left out (percent); %s, %s: the thresholds.
        # KIT-348 (DRAFT, VAL-913, R1): the clause "(%d%% of the samples at most)" is dropped for a model that stored no share.
        # KIT-404 (DRAFT, VAL-917; owner sets wording): the last sentences say "supported" is stability with no error rate.
        support_intro = paste("The model was trained again %d times, each time leaving out %s (%d%% of the samples at most), and each factor was matched",
            "to its closest factor in the new model by the weights of the features. A factor is marked as supported when",
            "the median of its correlations in these runs is at least %s, the lowest is at least %s, and no single sample",
            "carries more of it than 99%% of factors do in normally distributed data of the same size (the limit is shown",
            "beside each share). Supported means only that the factor stays the same when part",
            "of the study is left out and does not rest on one sample. It does not show that the factor is a real",
            "biological pattern, and it carries no error rate. A factor that fails may describe one sample or one run rather",
            "than a pattern in the study; treat it as unsupported. A factor that passes still needs other evidence, such as",
            "a clear difference between the groups. The cut-offs are provisional and have not been calibrated."),
        # KIT-404 (DRAFT, VAL-917; owner sets wording): counts of the KIT-403 counted run 49223274712 (VAL-954); no format slot.
        support_counts_sample = paste("How far to trust a pass: with single samples (or a tenth of the samples, or a tenth of the",
            "batches) left out this is a weak test. In simulated studies of 12, 24 and 36 samples that contained only noise,",
            "at least one of the five factors was still marked as supported in 193 of 300 studies. A real pattern that the model",
            "had found was marked as supported in 270 of 279 studies. These are counts from simulated studies, not an error",
            "rate for your study."),
        # KIT-404 (DRAFT, VAL-917; owner sets wording): whole batches, none folded; counts of the KIT-403 counted run 49223274712 (VAL-954); "0 of 62" (four-batch studies of 12, 24 and 36 samples: 7 + 17 + 38) and "0 of 88" count the studies where the one-batch pattern was found (KIT-403 audit A403-10).
        support_counts_batch = paste("How far to trust a pass: with whole batches of about a quarter of the samples left out this is",
            "a stricter test. In simulated studies of 12, 24 and 36 samples that contained only noise, with a quarter of the",
            "samples in each batch, a factor was marked as supported in 14 of 300 studies. A real pattern that the model had found",
            "was marked as supported in 258 of 279 studies (70 of 86 with 12 samples). A pattern present in one batch only was",
            "never marked as supported (0 of 62 studies of 12, 24 and 36 samples with batches of a quarter of the samples, and 0 of 88 with a third). These are",
            "counts from simulated studies, not an error rate for your study."),
        support_left_out_sample = "one sample",
        support_left_out_batch = "one batch",
        # %d: the number of folds.
        support_left_out_fold_sample = "one of %d groups of samples",
        support_left_out_fold_batch = "one of %d groups of batches",
        # %s: why the declared batch was not used.
        # DRAFT (VAL-913): says what the single-sample check cannot see.
        support_batch_not_used = paste("The batch you declared was not used to leave samples out: %s. With single samples left",
            "out, this check cannot tell a pattern of the study from a pattern of one batch."),
        # One text per cause (R5): an older model, the check turned off, fewer than four samples, every refit failed.
        support_not_assessed = paste("The support of the factors could not be assessed for this model (models trained before",
            "this check was added do not have it; train the model again to get it)."),
        support_not_assessed_turned_off = "Not assessed (turned off by the user).",
        support_not_assessed_too_few_samples = "Not assessed: the check needs at least four samples.",
        support_not_assessed_refits_failed = "Not assessed: every training with part of the study left out failed.",
        support_reason_turned_off = "turned off by the user",
        support_reason_too_few_samples = "fewer than four samples",
        support_reason_refits_failed = "every training with part left out failed",
        col_support_lowest = "Lowest correlation when part is left out",
        col_support_median = "Median correlation when part is left out",
        col_support_sample = "Sample holding most of the factor",
        col_support_share = "Share held by that sample",
        col_support_status = "Support",
        support_status_supported = "supported",
        support_status_not_supported = "not supported",
        support_status_not_assessed = "not assessed",
        support_reason_unstable = "changes when part of the study is left out",
        support_reason_single_sample = "rests mostly on one sample",
        # KIT-349 (VAL-854, S5; DRAFT). %s: the shares, data set by data set; %d: the number of features per data set.
        balance_statement = paste("Share of the model by data set: %s. Choosing at most %d features from each data set makes",
            "large data sets equal in size, but a small data set stays small, so data sets with fewer features have less",
            "weight in the factors. The data sets are not re-weighted."),
        # %s: the shares (no feature selection, so no cap).
        balance_statement_uncapped = paste("Share of the model by data set: %s. All features are used, so data sets with",
            "more features have more weight in the factors. The data sets are not re-weighted."),
        # KIT-349 (VAL-856, S9; DRAFT).
        concordance_heading = "Do protein and RNA agree gene by gene?",
        # %d: genes in both; %s: the groups compared; %s: Pearson r; %s: Spearman rho; %s: share with the same sign.
        concordance_intro = paste("%d genes have both a protein and an RNA measurement. Each log2 fold change is the average",
            "in %s minus the average in %s (the groups taken in alphabetical order, whatever order you declared; positive means",
            "higher in the first named group). Correlation of protein and RNA fold changes: %s (Pearson), %s (Spearman); the",
            "two agree in direction for %s of the genes."),
        concordance_low = paste("Protein and RNA fold changes agree poorly for these genes (correlation below %s). The",
            "factors of the model describe patterns shared by the data sets, and this gene-by-gene disagreement does not",
            "appear in them."),
        concordance_unavailable = "A protein-against-RNA table could not be made: %s.",
        # %s: the reason (DRAFT).
        concordance_reason_views = "the model does not have both a proteomics and a transcriptomics data set",
        concordance_reason_groups = "the samples do not fall in exactly two groups",
        concordance_reason_values = "the values of the data sets are not available here",
        concordance_reason_match = "too few genes could be matched between the two data sets",
        col_concordance_gene = "Gene",
        col_concordance_protein = "Protein",
        col_concordance_rna = "RNA gene",
        col_concordance_lfc_protein = "Protein log2 fold change",
        col_concordance_lfc_rna = "RNA log2 fold change",
        # KIT-348 (DRAFT, VAL-910/VAL-911). %s: the adjustment's name.
        association_intro_kruskal_wallis = paste("For each factor: the share of its variation that lies between the groups",
            "(R-squared of the factor's values, the same as under the other tests, and the same adjusted for the number of",
            "samples and groups), then this test's rank-based share (the same share worked out on the order of the values",
            "instead of the values themselves, so that one extreme sample cannot dominate it), the Kruskal-Wallis test's",
            "p-value, and the p-value adjusted for all the factors of the model, whichever are shown (%s). The rank-based",
            "share has a largest possible value below 100%% that depends on the group sizes (shown beside it), so do not read",
            "it against 50%%."),
        cell_not_tested = "not given (see How to read this)",
        cell_cannot_test = "cannot be computed (fewer than two groups or too few samples)",
        factor_values_heading = "Factor values per biological sample",
        weights_heading = "Features with the largest weights",
        # %d: the number of features.
        weights_intro = paste("The %d features with the largest weights, in absolute value, on the chosen factor in the",
            "chosen data set. A feature's weight says how strongly it follows the factor; its sign says in which",
            "direction. The scaled weight divides by the largest weight of that factor in that data set, so 1 or -1 marks",
            "the strongest feature.",
            # KIT-152 (audit SCI-16): the sign and the list's standing.
            "A factor's sign is arbitrary, so a direction has meaning only against the other features of the same factor.",
            "The list is exploratory: its order was not tested for stability."),
        weights_factor = "Factor",
        weights_view = "Data set",
        col_rank = "Rank",
        col_feature = "Feature",
        col_feature_id = "Identifier",
        col_weight = "Weight",
        col_weight_scaled = "Scaled weight",
        correlation_heading = "How the factors relate to each other",
        correlation_intro = paste("The correlation (Pearson) of the factors' values across the biological samples. Each",
            "factor is meant to capture its own pattern; a correlation far from 0 means two factors share part of theirs."),
        plot_dataset = "Data set",
        plot_factor = "Factor",
        plot_variance = "Variance explained in the selected features (%)",
        plot_group = "Group",
        plot_factor_value = "Factor value",
        plot_weight = "Weight",
        plot_weight_scaled = "Scaled weight",
        plot_correlation = "Correlation",
        # %s: the factor, then the data set.
        plot_weights_title = "%s, %s",
        save_heading = "Save the results",
        save_button = "Save tables and figures to the project",
        # %s: the time; %d: tables; %s: their folder; %d: figures; %s: their folder.
        save_done = "Saved at %s: %d tables to %s and %d figures to %s.",
        # %s: the reason.
        save_refused = "The results were not saved. %s",
        # KIT-152 correction. %d: the factors in the model.
        factors_shown_reset = paste("Some factors picked under \"Factors shown\" are not in this model, which has %d factors,",
            "so all factors are shown."),
        # KIT-152: the Results tab's settings (`integrationResultsParameterSpec()`), by the parameter's name as above.
        results_settings_heading = "Settings of the results",
        param_factors_shown = "Factors shown",
        choice_factors_shown_all = "all factors",
        param_top_features = "Number of features listed per factor and data set",
        param_weight_scale = "Weights shown",
        choice_weight_scale_scaled = "divided by the largest weight, so the strongest feature is 1 or -1",
        choice_weight_scale_raw = "as estimated",
        param_design_covariate = "Groups the factors are compared with",
        choice_design_covariate_group = "the group of each biological sample",
        param_association_test = "Test of each factor against the groups",
        choice_association_test_permutation = "variation between groups, with a permutation p-value",
        choice_association_test_anova = "one-way analysis of variance",
        # KIT-151 (plan item E).
        choice_association_test_kruskal_wallis = paste("Kruskal-Wallis rank test (does not assume the factor's values are",
            "normally distributed)"),
        help_association_test = paste("Choose the test before looking at the results. The default compares each factor with every",
            "other way of giving the samples to the groups, so its p-value cannot be smaller than the design allows; the",
            "analysis of variance assumes normally distributed values, and the Kruskal-Wallis test compares ranks instead."),
        param_p_adjust_method = "Adjustment of the p-values",
        choice_p_adjust_method_BH = "Benjamini-Hochberg",
        choice_p_adjust_method_holm = "Holm",
        choice_p_adjust_method_bonferroni = "Bonferroni",
        choice_p_adjust_method_none = "not adjusted",
        param_figure_format = "File type of the saved figures",
        choice_figure_format_png = "PNG image",
        choice_figure_format_pdf = "PDF",
        param_figure_width = "Width of the saved figures (inches)",
        param_figure_height = "Height of the saved figures (inches)",
        param_figure_dpi = "Resolution of the saved figures (dots per inch)",
        param_feature_values = "Values shown for the top features",
        choice_feature_values_model_input = "the values given to the model",
        help_feature_values = paste("The values each data set gave the model: the runs of a biological sample averaged, only",
            "the features the model used, and each feature scaled if that scaling was chosen; before MOFA2 centres and",
            "scales the data sets itself."),
        param_heatmap_scaling = "Heatmap colours",
        choice_heatmap_scaling_centre = "each feature centred on its mean",
        choice_heatmap_scaling_centre_scale = "each feature centred on its mean and scaled to standard deviation 1",
        help_heatmap_scaling = "For display only: the values shown in the scatter plots and saved in the table do not change.",
        param_umap = "Draw a UMAP map of the factors",
        param_umap_n_neighbors = "UMAP: number of neighbours",
        help_umap_n_neighbors = "At least 2, and fewer than the number of biological samples.",
        param_tsne = "Draw a t-SNE map of the factors",
        param_tsne_perplexity = "t-SNE: perplexity",
        help_tsne_perplexity = paste("Three times the perplexity must be less than the number of biological samples minus 1",
            "(below 6.33 with 20 samples)."),
        param_map_seed = "Random seed for the maps",
        help_map_seed = paste("Used by the UMAP map: on the same computer, the same factors, settings and seed give the",
            "same map. The t-SNE map starts from the factors' first two principal components and does not depend on the seed."),
        # KIT-152: the factor pair plot.
        pairs_heading = "Factors against each other",
        pairs_intro = paste("Each panel shows two factors; each point is one biological sample, coloured by its group. A",
            "factor's sign is arbitrary: a factor and its mirror image describe the same pattern."),
        plot_pairs_one = "Choose two or more factors in the settings to compare them in pairs.",
        # KIT-152: the top features' values against the factor (scatter) and as a heatmap.
        scatter_heading = "Values of the top features against the factor",
        # %d: the number of features.
        scatter_intro = paste("For the chosen factor and data set, each panel is one of the %d features with the largest",
            "weights in absolute value: its value in each biological sample against that sample's factor value. The",
            "features were chosen from this model, so a pattern is expected; the ranking is exploratory and was not tested",
            "for stability. A factor's sign is arbitrary: a feature with a negative weight falls as the factor rises."),
        # %s: the values in words.
        scatter_values = "Values shown: %s. Missing values are left out.",
        values_log2 = "the values given to the model, on the log2 scale the omic saved",
        values_log2_cpm = "the values given to the model, in log2 counts per million as the omic saved them",
        values_feature_zscore = "the values given to the model, each feature scaled to mean 0 and standard deviation 1",
        values_unknown = "the values given to the model, on the scale the omic saved",
        plot_values_log2 = "Value given to the model (log2)",
        plot_values_log2_cpm = "Value given to the model (log2 counts per million)",
        plot_values_feature_zscore = "Value given to the model (scaled per feature)",
        plot_values_unknown = "Value given to the model",
        # %s: the factor.
        plot_scatter_x = "%s value",
        # %s: the factor, then the data set.
        plot_scatter_title = "%s, %s: features with the largest weights",
        plot_scatter_caption = "Panels in order of the weight's absolute value; missing values left out.",
        heatmap_heading = "Heatmap of the top features",
        heatmap_intro_centre = paste("The same features and values, each feature centred on its mean across the biological",
            "samples, for display only; samples in order of the factor's value, features in order of rank."),
        heatmap_intro_centre_scale = paste("The same features and values, each feature centred on its mean and scaled to",
            "standard deviation 1 across the biological samples, for display only; samples in order of the factor's value,",
            "features in order of rank."),
        plot_heatmap_centre = "Value given to the model,\ncentred per feature",
        plot_heatmap_centre_scale = "Value given to the model,\ncentred and scaled per feature",
        # %s: the factor.
        plot_heatmap_x = "Biological samples, in order of %s",
        plot_heatmap_caption = "For display only; the saved table holds the values given to the model.",
        # KIT-152: the UMAP and t-SNE maps of the factors.
        maps_heading = "Maps of the factors (UMAP, t-SNE)",
        maps_off = paste("No map is drawn. Tick \"Draw a UMAP map of the factors\" or \"Draw a t-SNE map of the factors\"",
            "in the settings above to draw one."),
        # %d: the biological samples on the map.
        maps_caution = paste("These maps are a picture of the factors, not evidence of groups. With %d biological samples",
            "they are unstable, and the distances between points and the sizes of clusters on them have no meaning. On",
            "another computer the same map can come out slightly different."),
        # KIT-152 correction: what each map depends on, shown with that map only.
        maps_caution_umap = "The UMAP map changes with the random seed and with the number of neighbours.",
        maps_caution_tsne = paste("The t-SNE map starts from the factors' first two principal components, so it does not",
            "depend on the random seed; it changes with the perplexity."),
        # %s: the data sets.
        maps_caution_group_corrected = paste("In %s, unwanted variation was removed with the groups as replicate sets, so",
            "the groups separate on these maps by construction."),
        map_umap = "UMAP",
        map_tsne = "t-SNE",
        # %s: the map; %d: 1 or 2.
        plot_map_axis = "%s %d",
        # %s: the map; %d: factors, biological samples; %s: the settings.
        plot_map_title = "%s of %d factors, %d biological samples (%s)",
        # %d: neighbours, seed.
        map_settings_umap = "%d neighbours, seed %d",
        # %s: perplexity; %d: seed.
        map_settings_tsne = "perplexity %s, seed %d",
        # %d: the factors in the model.
        map_refused_factors = "The map was not drawn: a map needs two or more factors, and the model has %d.",
        # %d: neighbours, biological samples, the largest number allowed.
        map_refused_neighbors = paste("The UMAP map was not drawn: the number of neighbours is %d, but with %d biological",
            "samples it must be at least 2 and at most %d."),
        # %s: perplexity; %d: biological samples; %s: the limit.
        map_refused_perplexity = paste("The t-SNE map was not drawn: the perplexity is %s, but with %d biological samples it",
            "must be above 0 and below %s (three times the perplexity must be less than the number of samples minus 1)."),
        # %s: the map, then the software.
        map_unavailable = "The %s map cannot be drawn on this computer: the software %s is not installed.",
        # KIT-142: the Record tab (its own words are `integrationRecordTexts()`).
        tab_record = " Record",
        step_record = "Record",
        # KIT-141: the Enrichment tab.
        tab_enrichment = " Enrichment",
        step_enrichment = "Enrichment",
        enrich_heading = "Enrichment of a factor",
        enrich_intro = paste("Find the biological processes, pathways or compound classes that follow a factor. Every",
            "measured feature of the chosen data set, not only those given to the model, is ranked by how closely its",
            "values follow the factor across the biological samples (a correlation from -1 to 1). Proteins and genes are",
            "tested with STRING; metabolites and lipids with KEGG or Reactome pathways."),
        enrich_optional = "This step is optional: the Record tab is open without it.",
        enrich_not_trained = "Train a model at the Model tab first.",
        enrich_factor = "Factor",
        enrich_view = "Data set",
        enrich_database = "Database",
        enrich_database_string = "STRING (proteins and genes)",
        enrich_database_kegg = "KEGG pathways (metabolites and lipids)",
        enrich_database_reactome = "Reactome pathways (metabolites and lipids)",
        enrich_id_column = "Column of the feature table holding the compound identifiers",
        enrich_id_column_kegg = "KEGG compound identifiers (such as C00031) are needed.",
        enrich_id_column_reactome = "ChEBI identifiers (such as CHEBI:17234 or 17234) are needed.",
        enrich_settings_heading = "Settings",
        enrich_correlation_method = "Correlation",
        enrich_correlation_pearson = "Pearson (straight-line relation)",
        enrich_correlation_spearman = "Spearman (rank order)",
        enrich_min_samples = "Smallest number of biological samples a feature needs to be ranked",
        enrich_string_species = "STRING species number (9606 is human, 10090 mouse)",
        enrich_string_fdr = "STRING: show terms up to this false discovery rate",
        enrich_kegg_organism = "KEGG organism code (hsa is human, mmu mouse)",
        enrich_reactome_organism = "Reactome organism (such as Homo sapiens)",
        enrich_min_set = "Smallest pathway tested (measured compounds in it)",
        enrich_max_set = "Largest pathway tested (measured compounds in it)",
        enrich_seed = "Seed of the pre-ranked and permutation tests (the correlation-adjusted tests use none)",
        enrich_key = "Your STRING key",
        enrich_key_note = paste("STRING needs a personal key (free from string-db.org). It is used only for this query",
            "and is never saved, recorded or written to a file. Enter it each time."),
        enrich_kegg_terms = paste("KEGG's tables are free for academic use only; other users need a licence from KEGG",
            "(Pathway Solutions, www.pathway.jp) before downloading them."),
        enrich_download = "Download the pathway tables",
        enrich_downloading = "Downloading the pathway tables.",
        # %s: database, release; %d: rows.
        enrich_downloaded = "%s tables downloaded: %s, %d rows.",
        enrich_run = "Run the enrichment",
        enrich_running = "Running the enrichment.",
        # KIT-364 (DRAFT): shown for STRING only (a web service that can take many minutes); the owner sets the wording.
        enrich_running_string = paste("Running the enrichment. This is usually a few minutes, and sometimes 15 or more.",
            "The window may not respond until it finishes; please leave it open."),
        # DRAFT WORDING (VAL-1204): KIT-361, the STRING query and the pathway-table download as cancellable background tasks;
        # the owner sets the wording. `enrich_running_string` stays for the synchronous route (no Cancel there).
        enrich_running_string_background = paste("Running the enrichment. This is usually a few minutes, and sometimes 15 or more.",
            "You can keep working, or press Cancel to stop it."),
        enrich_cancel = "Cancel",
        enrich_cancelled = "The enrichment was cancelled. No result was kept. Run it again when you are ready.",
        enrich_crashed = "The enrichment stopped unexpectedly. No result was kept. Try again.",
        enrich_stale = paste("The enrichment was stopped because the model changed while it was running. No result was kept.",
            "Run it again."),
        enrich_downloading_background = "Downloading the pathway tables. You can press Cancel to stop it.",
        enrich_download_cancelled = "The download was cancelled. No tables were kept.",
        # %s: the reason.
        enrich_refused = "The enrichment was not run. %s",
        # %s: factor, data set, database, release.
        enrich_done = "%s in %s against %s (%s).",
        # %d: measured, ranked, too few samples, no spread, internal standards.
        enrich_counts = paste("Features: %d measured, %d ranked, %d left out for too few samples, %d left out for no",
            "spread, %d internal standards left out."),
        # KIT-429 (DRAFT, WORDING-093): the form of an identifier is checked here, not its presence in a database.
        # %d: identifiers in the right form, not in the right form, set aside as a second feature on one identifier.
        enrich_mapping = paste("Identifiers in the right form for the database: %d; not in the right form: %d; set aside",
            "as a second feature on one identifier: %d."),
        # KIT-433 (DRAFT; the owner sets the wording): the reference organism route of STRING.
        enrich_reference_label = "Use the reference organism mapping",
        # %s: the reference organism; %s: its STRING species.
        enrich_reference_help = paste("Your organism is not in STRING. This option uses the mapping you made in the",
            "reference mapping step: each protein is matched to its counterpart in %s, and the counterpart's STRING",
            "identifier is sent to STRING for species %s. Proteins without a counterpart, or with more than one match, are",
            "left out, and the analysis says how many. The mapping has not been validated yet."),
        # The manual alternative (K433-11): help text only, not automated.
        enrich_reference_manual = paste("You can also upload your own protein sequences to STRING's website, which creates",
            "your organism there. That organism is for STRING's own website: this tab accepts only a whole-number STRING",
            "species and cannot use the identifiers an uploaded organism receives (for example STRG0...). Accepting them",
            "would be a separate scope decision."),
        # %d: resolved, ranked features; %.0f: the share; %s: the reference; %d: ambiguous; %s: the "no match" phrase (below);
        # %d: set aside.
        enrich_reference = paste("%d of %d features (%.0f%%) could be matched to a STRING identifier of %s; %d matched more",
            "than one entry and were left out; %s; %d were set aside because several features share one",
            "identifier."),
        # DRAFT WORDING (VAL-1206; the owner sets the final wording). The "no match" count in its two causes. %d: no match;
        # %d: with no partner in the reference organism; %d: with a partner that has no STRING identifier.
        enrich_reference_no_match = "%d had no match",
        enrich_reference_no_match_split = paste("%d had no match (%d have no partner in the reference organism; %d have a",
            "partner that has no STRING identifier)"),
        # %.0f: the share.
        enrich_reference_floor = paste("Only %.0f%% of the features could be matched, so the enrichment describes only part",
            "of your data. Interpret it with care."),
        # %s: the database; %d: found in its pathway table, with an identifier in the right form, not in the table.
        enrich_in_table = paste("Found in the downloaded %s pathway table for this organism: %d of the %d identifiers in",
            "the right form; %d are not in the table."),
        enrich_in_table_not_recorded = paste("Found in the pathway table: not recorded (this result was made before the",
            "count was added)."),
        # %d: sent, with an entry in STRING's name look-up, with none.
        enrich_string_lookup = paste("Sent to STRING: %d identifiers. STRING's name look-up has an entry for %d of them and",
            "none for %d."),
        # %d: sent.
        enrich_string_lookup_unavailable = paste("STRING's name look-up could not be reached, so it is not known how many",
            "of the %d identifiers STRING has an entry for."),
        enrich_string_lookup_not_recorded = "Not recorded: this STRING answer was saved before the look-up was added.",
        # %s, %s: terms returned, of them publications (one count sentence for STRING).
        enrich_string_tests = "STRING returned %s terms, of them %s publications.",
        enrich_string_caution = paste("STRING tests each gene as if it were independent of the others. Genes that vary",
            "together make its p-values too small, and when a large share of your data set follows the factor it returns",
            "very many terms. This app has not measured STRING's error rate."),
        # %s: the feature, its data set; %d: +1 or -1.
        enrich_direction = paste("Direction: the factor is oriented so that its largest weight (%s in %s) is positive",
            "(multiplied by %d). Terms at the top of the list follow the factor; terms at the bottom go against it."),
        # %d: terms or pathways.
        enrich_tests = paste("%d terms or pathways in the table. P-values are adjusted within this factor, data set and",
            "database only, not across factors, data sets or databases."),
        enrich_none = "No term or pathway passed the threshold.",
        enrich_terms_heading = "Enriched terms and pathways",
        # VAL-1215 (3), DRAFT WORDING FOR THE OWNER (VAL-41): the enrichment plot and its save. %s: factor, data set, detail.
        enrich_plot_heading = "Enrichment plot",
        enrich_plot_title = "%s, %s: enriched terms (%s)",
        enrich_plot_legend = "Direction",
        enrich_plot_axis = "-log10 adjusted p-value",
        enrich_plot_reference = "reference organism route",
        enrich_plot_adjusted = "adjusted for removed RUV factors",
        enrich_plot_test_camera = "camera",
        enrich_plot_test_camera_floor = "camera with negative correlations counted as zero",
        enrich_plot_test_camera_pr = "cameraPR",
        enrich_plot_test_permutation = "permutation",
        enrich_plot_test_gsea = "pre-ranked test (GSEA)",
        # %d: the number of terms the plot draws at most.
        enrich_plot_note = paste("The plot shows at most %d terms or pathways: those with an adjusted p-value below 0.05 and the",
            "smallest adjusted p-value, over all categories (STRING's Publications are left out). The bar is -log10 of the",
            "adjusted p-value, and the category is written beside each term. Positive (red): the term's features follow the",
            "factor (STRING: the top of the ranked list; KEGG and Reactome: Up, or a positive NES). Negative (blue): they go",
            "against it (STRING: the bottom; Down, or a negative NES). Both (black): STRING found the term enriched at both ends.",
            "The table below lists every term returned."),
        # %d: terms with an adjusted p-value below 0.05 whose direction could not be read.
        enrich_plot_unplaced = "%d terms below the threshold are not drawn because their direction could not be read.",
        enrich_plot_none = paste("No term, other than STRING's Publications, has an adjusted p-value below 0.05 with a direction that",
            "can be read, so there is no plot."),
        enrich_save = "Save the table and the plot",
        enrich_saved = "Saved %d table and %d figure files: tables in %s, figures in %s.",
        # KIT-183 (VAL-51, VAL-53; proposed wording, VAL-41: the owner edits before release). The numbers in brackets
        # are the simulation's measured rates (docs/qa/workflow-execution/kit/kit-183/results.md), written in as constants.
        # VAL-115 (4): the permutation notes take the number of reorderings chosen (%s; their literal % doubled), and every
        # offered test's note gives the caution about paired, repeated or batched samples.
        # KIT-191 (VAL-85 (2), VAL-97): four tests, each note per kind of data set (metabolites, shown also for lipids;
        # genes and proteins, through Gene Ontology), its figures from KIT-183's counted simulation (run 45225854502)
        # as `INTEGRATION_ENRICHMENT_TEST_EVIDENCE` holds them; regenerated by kit-191/evidence-k191.R (U14).
        enrich_test = "Test",
        enrich_test_camera = "Correlation-adjusted test (camera), the default",
        enrich_test_camera_floor = "Correlation-adjusted test, negative correlations counted as zero (camera)",
        enrich_test_permutation = "Permutation of the factor's values (PCGSE)",
        enrich_test_gsea = "Pre-ranked test (GSEA)",
        enrich_test_camera_pr = "Correlation-adjusted test with an assumed correlation (cameraPR)",
        enrich_test_camera_note_genes_proteins = paste("Each feature's values are regressed on the factor across the",
            "biological samples. A term is called when its features follow the factor more closely, in one direction, than",
            "the other features, allowing for how strongly the term's features vary together, as measured in these data",
            "(limma camera; Wu and Smyth 2012). Only features measured in every biological sample of this data set can be",
            "used. The factor was learned from these same data, which the test does not allow for, so read the result as a",
            "list of terms worth a closer look, not as proof. In a check on simulated data with 12 biological samples, terms",
            "with no link to the factor were called at the 5 % level in 0.4 to 6.6 % of cases, depending on the kind of",
            "term; terms made only of the most variable features, the ones the model selects, were called in up to 10.1 %",
            "even when the factor was replaced by values unrelated to the data, and in up to 12.8 % on factors weaker than",
            "the main effect. In the same check, terms of 10 genes or proteins in which half the features truly followed",
            "the main factor were found in 60 to 62 % of cases, and terms of 30 such features in 99 to 100 % (in result",
            "tables of about 120 to 150 terms, about 1 in 6 truly linked).",
            "It treats the biological samples as independent, which samples taken in pairs, repeatedly from one subject,",
            "or in batches are not."),
        enrich_test_camera_note_metabolites = paste("Each feature's values are regressed on the factor across the biological",
            "samples. A term is called when its features follow the factor more closely, in one direction, than the other",
            "features, allowing for how strongly the term's features vary together, as measured in these data (limma",
            "camera; Wu and Smyth 2012). Only features measured in every biological sample of this data set can be used.",
            "The factor was learned from these same data, which the test does not allow for, so read the result as a list",
            "of terms worth a closer look, not as proof. In a check on simulated metabolite data with 12 biological",
            "samples, terms with no link to the factor were called at the 5 % level in 0.4 to 4.5 % of cases, depending on",
            "the kind of term; terms made only of the most variable features, the ones the model selects, were called in",
            "up to 4.5 % even when the factor was replaced by values unrelated to the data, and in up to 6.7 % on factors",
            "weaker than the main effect. In the same check, terms of 5 metabolites, 2 of them truly following the main",
            "factor, were found in 2.0 to 2.2 % of cases (in result tables of about 90 terms, about 1 in 9 truly linked).",
            "It treats the biological samples as independent, which samples taken in pairs, repeatedly from one subject,",
            "or in batches are not."),
        enrich_test_camera_floor_note_genes_proteins = paste("The correlation-adjusted test, with any negative correlation",
            "measured between a term's features counted as zero (limma's own default). This never makes a p-value smaller,",
            "so it never calls a term that the default test does not call. In a check on simulated data with 12 biological",
            "samples, terms with no link were called at the 5 % level in 1.1 to 5.1 % of cases against values unrelated to",
            "the data, depending on the kind of term, and terms made only of the most variable features in up to 5.5 % (the",
            "default test: up to 10.1 %); terms of 10 genes or proteins in which half the features truly followed the main",
            "factor were found in 47 to 50 % of cases (the default test: 60 to 62 %; 30 features: 99 %) (in result tables",
            "of about 120 to 150 terms, about 1 in 6 truly linked). With 6 biological samples it found at most 12 % of such",
            "terms of 10 or 30 features. On factors weaker than the main effect, terms of features the model used were",
            "called in up to 12.8 %, as with the default test. The factor was learned from these same data, which the test",
            "does not allow for.",
            "It treats the biological samples as independent, which samples taken in pairs, repeatedly from one subject,",
            "or in batches are not."),
        enrich_test_camera_floor_note_metabolites = paste("The correlation-adjusted test, with any negative correlation",
            "measured between a term's features counted as zero (limma's own default). This never makes a p-value smaller,",
            "so it never calls a term that the default test does not call. In a check on simulated metabolite data with 12",
            "biological samples, terms with no link to the factor were called at the 5 % level in 1.7 to 3.6 % of cases",
            "against values unrelated to the data, depending on the kind of term (the default test: 3.4 to 4.5 %); terms of",
            "5 metabolites, 2 of them truly following the main factor, were found in 0.1 to 0.2 % of cases (the default",
            "test: 2.0 to 2.2 %) (in result tables of about 90 terms, about 1 in 9 truly linked). On factors weaker than the",
            "main effect, terms of metabolites the model used were called in up to 6.7 %, as with the default test. No lipid",
            "data were simulated. The factor was learned from these same data, which the test does not allow for.",
            "It treats the biological samples as independent, which samples taken in pairs, repeatedly from one subject,",
            "or in batches are not."),
        enrich_test_permutation_note_genes_proteins = paste("Each feature's correlation with the factor is compared with",
            "what %s random reorderings of the factor's values across the biological samples give, so features that",
            "vary together keep varying together (the permutation test of PCGSE, Frost et al. 2015). The reorderings stand",
            "for a factor that follows no feature; this factor was learned from these same data and follows the features",
            "it was learned from, which no reordering reproduces, so the test does not allow for that. It treats the",
            "biological samples as interchangeable, which samples taken in pairs, repeatedly from one subject, or in",
            "batches are not. In a check on simulated data with 12 biological samples, terms with no link were called at",
            "the 5 %% level in 4.8 to 5.3 %% of cases against values unrelated to the data, whatever the kind of term (the",
            "most variable features: 4.9 to 5.3 %%), and in 0.4 to 4.4 %% on the main factor; terms of 10 genes or proteins",
            "in which half the features truly followed the main factor were found in 39 to 52 %% of cases (the default",
            "test: 60 to 62 %%), of 30 in 80 to 96 %% (in result tables of about 120 to 150 terms, about 1 in 6 truly",
            "linked). With 6 biological samples it found 0.2 to 3.2 %% of such terms (10 to 100 features). On factors",
            "weaker than the main effect, terms of features the model used were called in up to 12.7 %%."),
        enrich_test_permutation_note_metabolites = paste("Each feature's correlation with the factor is compared with what",
            "%s random reorderings of the factor's values across the biological samples give, so features that vary",
            "together keep varying together (the permutation test of PCGSE, Frost et al. 2015). The reorderings stand for a",
            "factor that follows no feature; this factor was learned from these same data and follows the features it was",
            "learned from, which no reordering reproduces, so the test does not allow for that. It treats the biological",
            "samples as interchangeable, which samples taken in pairs, repeatedly from one subject, or in batches are not.",
            "In a check on simulated metabolite data with 12 biological samples, terms with no link to the factor were",
            "called at the 5 %% level in 4.2 to 5.2 %% of cases against values unrelated to the data, whatever the kind of",
            "term, and in 0.6 to 4.7 %% on the main factor; terms of 5 metabolites, 2 of them truly following the main",
            "factor, were found in 1.0 %% of cases (the default test: 2.0 to 2.2 %%) (in result tables of about 90 terms,",
            "about 1 in 9 truly linked). On factors weaker than the main effect, terms of metabolites the model used were",
            "called in up to 8.6 %% (the default test: 6.7 %%). No lipid data were simulated."),
        enrich_test_gsea_note_genes_proteins = paste("Every feature is ranked by its correlation with the factor, and a",
            "term is called when its features sit nearer the top or the bottom of the list than chance (GSEA). The test",
            "shuffles features as if each were independent. Features that vary together, such as the members of one",
            "pathway or one complex, make its p-values too small: in a check on simulated data with 12 biological samples,",
            "terms with no link to the factor whose features were correlated at 0.3 were called at the 5 % level in 40.2",
            "to 43.0 % of cases (terms of 10 to 100 genes or proteins), against 5 % expected. The factor was learned from",
            "these same data. Use it to explore; it also uses features with missing values, whose correlations, computed",
            "on fewer samples, are noisier and sit more often near the ends of the list. In the same check, terms of 10",
            "genes or proteins in which half the features truly followed the main factor were found in 63 to 72 % of",
            "cases, a figure that comes with the excess on correlated terms above (in result tables of about 120 to 150",
            "terms, about 1 in 6 truly linked).",
            "It treats the biological samples as independent, which samples taken in pairs, repeatedly from one subject,",
            "or in batches are not."),
        enrich_test_gsea_note_metabolites = paste("Every feature is ranked by its correlation with the factor, and a term",
            "is called when its features sit nearer the top or the bottom of the list than chance (GSEA). The test shuffles",
            "features as if each were independent. Features that vary together, such as the members of one pathway, make",
            "its p-values too small: in a check on simulated metabolite data with 12 biological samples, terms with no",
            "link to the factor whose features were correlated at 0.3 were called at the 5 % level in 13.5 % of cases",
            "(terms of 5 to 10 metabolites), against 5 % expected. The factor was learned from these same data. Use it to",
            "explore; it also uses features with missing values, whose correlations, computed on fewer samples, are",
            "noisier and sit more often near the ends of the list. In the same check, terms of 5 metabolites, 2 of them",
            "truly following the main factor, were found in 1.0 to 1.3 % of cases (in result tables of about 90 terms,",
            "about 1 in 9 truly linked).",
            "It treats the biological samples as independent, which samples taken in pairs, repeatedly from one subject,",
            "or in batches are not."),
        enrich_test_camera_pr_note = paste("Like the correlation-adjusted test, but with the correlation between a",
            "term's features assumed to be 0.01 instead of measured (not offered in this release: the correlation-adjusted",
            "test with the correlation measured held the error rate in the check on simulated data). Terms whose features vary together more strongly get p-values that are too",
            "small: 29.9 % of terms with no link to the factor, correlated at 0.3, were called at the 5 % level.",
            "The factor was learned from these same data. Read the result as a list of terms worth a closer look, not as",
            "proof."),
        # KIT-184 (VAL-58 (1)): for the tests that have no design (the pre-ranked and permutation tests) on a model trained
        # on RUV-corrected values.
        enrich_values_ruv_note = paste("This model was trained on RUV-corrected values, but this result uses the",
            "normalised values before RUV correction without the unwanted factors the correction removed; variation the",
            "correction removed stays in them, which lowers power and, if it follows the factor, can bias the result."),
        # KIT-184 (VAL-53 (1), VAL-58, VAL-62, VAL-160; ticket 5.5). DRAFTS for the owner's wording pass (VAL-41), listed
        # verbatim in docs/qa/workflow-execution/kit/kit-184/wording.md. The setting is off unless chosen (VAL-160). The
        # numbers are those of the counted simulation (run 45353248796; kit-184/results.md): what the adjustment kept,
        # and its limit, in the words the results audit proposed (K184-R12). The setting, the label of the form with
        # every result of a test that has a design, and the sentences of each form.
        enrich_adjust_ruv = "Adjust for removed RUV factors",
        enrich_adjust_ruv_help = paste("Off unless you switch it on. On: each feature is tested for what it shares with",
            "the factor beyond the unwanted factors that the RUV correction removed from this data set. In a check on",
            "simulated data this kept false calls within the checked limit (at most 5.4 %) for the kinds of sets with no",
            "link to what was tested that the check decided on; sets made only of the most variable features were called",
            "more often (up to 9.4 %, 6.8 % without it), and so were sets in which half the features truly followed the",
            "main factor, tested against an unrelated covariate (up to 8.6 %, up to 7.0 % without it); it found more true",
            "terms than off (with as many factors removed as were planted; with four removed where two were planted it",
            "found fewer). Because the unwanted factors are estimated, sets of features that share them can still be",
            "called when that variation follows the factor: in a check on simulated data where it followed the groups,",
            "such sets were called on the model's main factor in 8.1 to 29.6 % of cases with the adjustment and in 2.0 to",
            "11.2 % without it. Off: the values before RUV are tested without those factors. On needs a data set to which",
            "the omic applied RUV. The setting does not apply to the pre-ranked test, the permutation test or STRING."),
        # %d: the removed factors in the design.
        enrich_adjust_label_yes = "Adjusted for removed RUV factors: yes (%d factor(s)).",
        enrich_adjust_label_no = "Adjusted for removed RUV factors: no.",
        # %d: the removed factors in the design, the same, the residual degrees of freedom. These three notes are filled
        # with sprintf(), so a per cent sign in them is written doubled.
        enrich_values_ruv_covariates_note = paste("This model was trained on values corrected for unwanted variation",
            "(RUV). The test reads the values before that correction and puts the %d unwanted factors the correction",
            "removed from this data set into its model, so a feature counts only for what it shares with the factor",
            "beyond those unwanted factors. For features measured in every run the regression is exactly that of the same",
            "model (the factor and these %d unwanted factors) fitted to the corrected values, with %d residual degrees of",
            "freedom; the test's variance trend reads each feature's average before the correction, so its p-values can",
            "differ where the correction moved a feature's level. It is not the test of the corrected values on the factor",
            "alone. The unwanted factors were estimated from these same data and are treated as known. Because the",
            "unwanted factors are estimated, sets of features that share them can still be called when that variation",
            "follows the factor: in a check on simulated data where it followed the groups, such sets were called on the",
            "model's main factor in 8.1 to 29.6 %% of cases with the adjustment and in 2.0 to 11.2 %% without it."),
        # An approximate set of factors (VAL-58 (6)): no sentence claims an exact match. %d: the removed factors in the
        # design, the residual degrees of freedom.
        enrich_values_ruv_covariates_note_approximate = paste("This model was trained on values corrected for unwanted",
            "variation (RUV). The test reads the values before that correction and puts the %d unwanted factors the",
            "correction removed from this data set into its model, so a feature counts only for what it shares with the",
            "factor beyond those unwanted factors. The model has %d residual degrees of freedom. It is not the test of the",
            "corrected values on the factor alone. The unwanted factors were estimated from these same data and are",
            "treated as known. Because the unwanted factors are estimated, sets of features that share them can still be",
            "called when that variation follows the factor: in a check on simulated data where it followed the groups,",
            "such sets were called on the model's main factor in 8.1 to 29.6 %% of cases with the adjustment and in 2.0 to",
            "11.2 %% without it."),
        # %d: the factors the correction declared; %s: the share of what it removed that lies within them.
        enrich_removed_approximate = paste("Runs were removed after the correction, or it removed variation outside these",
            "%d factors: %s of what it removed lies within them, so the match with the corrected values is approximate for",
            "every feature."),
        # %d: the removed factors in the design.
        enrich_values_adjusted_default_note = paste("This model was trained on the values before RUV correction. For this",
            "result the adjustment for removed RUV factors was switched on: the test puts the %d unwanted factors that the",
            "omic's RUV correction removed from this data set into its model, so a feature counts only for what it shares",
            "with the factor beyond those unwanted factors. If the factor itself follows them, little is left to test (see",
            "the share below). The unwanted factors were estimated from these same data and are treated as known. Because",
            "the unwanted factors are estimated, sets of features that share them can still be called when that variation",
            "follows the factor: in a check on simulated data where it followed the groups, such sets were called on the",
            "model's main factor in 8.1 to 29.6 %% of cases with the adjustment and in 2.0 to 11.2 %% without it."),
        # The form without the adjustment on a model trained on RUV-corrected values: the default (VAL-160). Its numbers
        # are the ranges over the three simulated data sets where the unwanted variation followed the groups.
        enrich_values_ruv_unadjusted_note = paste("This model was trained on RUV-corrected values. This result is the form",
            "without the adjustment for removed RUV factors, which is the default (the adjustment is optional): it tests",
            "the normalised values before RUV correction without the unwanted factors the correction removed. Its degrees",
            "of freedom are counted correctly, but variation the correction removed stays in the values, which lowers",
            "power. In a check on simulated data where the unwanted variation followed the groups, sets of features",
            "sharing it were called on the model's main factor in 2.0 to 11.2 % of cases in this form and in 8.1 to 29.6 %",
            "with the adjustment."),
        # The counts of a result with the removed factors, in three sentences (the second is left out for an approximate
        # set of factors). %d: the removed factors in the design, biological samples, residual degrees of freedom.
        enrich_test_covariates_design = paste("Design: intercept, factor and %d removed unwanted factor(s); %d biological",
            "samples, %d residual degrees of freedom."),
        # %d: the features used that were measured in every run, the features used.
        enrich_test_covariates_runs = paste("%d of the %d features used were measured in every run; for the others the",
            "correction worked feature by feature and the match with the corrected values is approximate."),
        # %s: the share of the factor's variance the removed factors explain, the share expected by chance.
        enrich_test_covariates_share = paste("The removed unwanted factors explain %s of this factor's variation across",
            "these samples (about %s would be expected for an unrelated factor)."),
        # The three composed (%d, %d, %d; %d, %d; %s, %s), as shown for an exact set of factors.
        enrich_test_covariates_counts = paste("Design: intercept, factor and %d removed unwanted factor(s); %d biological",
            "samples, %d residual degrees of freedom. %d of the %d features used were measured in every run; for the others",
            "the correction worked feature by feature and the match with the corrected values is approximate. The removed",
            "unwanted factors explain %s of this factor's variation across these samples (about %s would be expected for an",
            "unrelated factor)."),
        enrich_factor_removed_overlap = paste("More than half of this factor's variation across the samples of this data",
            "set follows the unwanted factors removed from it. Little is left to test here, and in this data set the factor",
            "may reflect variation the correction treated as unwanted."),
        # %d: the removed factors, the residual degrees of freedom, the smallest number at which the rate was checked.
        enrich_test_few_df = paste("With %d removed factor(s) in the model this test has %d residual degrees of freedom,",
            "fewer than the smallest number (%d) at which its error rate was checked."),
        # camera_floor with the removed factors (KIT-191 8.2 item 4; D3 (a): its measured power, arm 3 of the counted
        # simulation, sets of 10 on the main factor, the gene and protein data sets of both deciding cells).
        enrich_floor_covariates_note = paste("False calls are at most those of the correlation-adjusted test with the same",
            "unwanted factors (counting negative correlations as zero never makes a p-value smaller). In a check on",
            "simulated data with 12 biological samples and 2 removed factors, terms of 10 features in which half the",
            "features truly followed the main factor were found in 13 to 32 % of cases with these factors in the model (the",
            "correlation-adjusted test: 30 to 48 %)."),
        enrich_caution = paste("Exploratory: the factor was learned from these same data, so these terms are worth a",
            "closer look, not proof. P-values are adjusted within this factor, data set and database only."),
        # %s: the factor's variance explained, the largest factor's (r2_percent of the data set's model features), the
        # kind of simulated data, the kind of term, the entry's test's figure (row E of the evidence table), the test.
        enrich_factor_strength = paste("In this data set, this factor explains %s of the variance of the features the",
            "model was trained on (the factor that explains most explains %s). In a check on simulated %s, on factors",
            "weaker than the main effect, %s were called in up to %s of cases by the %s, although they had no link to the",
            "simulated biology; no error rate is claimed for such factors."),
        # VAL-115 (4): the kind of simulated data, the lipid case in one bracket after it.
        enrich_strength_kind_genes_proteins = "gene and protein data",
        enrich_strength_kind_metabolites = "metabolite data",
        enrich_strength_kind_lipids = "metabolite data (no lipid data were simulated)",
        enrich_strength_terms_genes_proteins = paste("terms made of features the model used, or of features that vary",
            "together with them"),
        enrich_strength_terms_metabolites = "terms of metabolites the model used",
        # The tests as a sentence names them.
        enrich_test_phrase_camera = "correlation-adjusted test",
        enrich_test_phrase_camera_floor = "correlation-adjusted test with negative correlations counted as zero",
        enrich_test_phrase_permutation = "permutation test",
        enrich_test_phrase_gsea = "pre-ranked test",
        enrich_test_phrase_camera_pr = "correlation-adjusted test with an assumed correlation",
        # %d: the data set's biological samples (fewer than 11, the smallest number at which the error rates were decided).
        enrich_test_few_samples_camera_genes_proteins = paste("This data set has %d biological samples, fewer than the",
            "smallest number (11) at which the tests' error rates were decided; at 6 samples, terms with no link to the",
            "factor were called at the 5 %% level in up to 5.0 %% of cases (terms of the most variable features: up to",
            "9.9 %%), and terms of 30 features half following the factor were found in 23 to 44 %%."),
        enrich_test_few_samples_camera_floor_genes_proteins = paste("This data set has %d biological samples, fewer than",
            "the smallest number (11) at which the tests' error rates were decided; at 6 samples, terms with no link to the",
            "factor were called at the 5 %% level in up to 4.1 %% of cases (terms of the most variable features: up to",
            "2.7 %%), and terms of 30 features half following the factor were found in 0 to 12 %%."),
        enrich_test_few_samples_permutation_genes_proteins = paste("This data set has %d biological samples, fewer than",
            "the smallest number (11) at which the tests' error rates were decided; at 6 samples, terms with no link to the",
            "factor were called at the 5 %% level in up to 5.3 %% of cases (terms of the most variable features: up to",
            "5.3 %%), and terms of 30 features half following the factor were found in 0.7 to 1.9 %%."),
        enrich_test_few_samples_gsea_genes_proteins = paste("This data set has %d biological samples, fewer than the",
            "smallest number (11) at which the tests' error rates were decided; at 6 samples, terms with no link to the",
            "factor were called at the 5 %% level in up to 5.2 %% of cases (64.7 %% when the term's features vary",
            "together; terms of the most variable features: up to 6.2 %%), and terms of 30 features half following the",
            "factor were found in 95 to 99 %%."),
        enrich_test_few_samples_camera_metabolites = paste("This data set has %d biological samples, fewer than the",
            "smallest number (11) at which the tests' error rates were decided; at 6 samples, terms with no link to the",
            "factor were called at the 5 %% level in up to 3.7 %% of cases (terms of the most variable features: up to",
            "3.8 %%), and terms of 5 metabolites, 2 following the factor, were found in 0.1 to 0.2 %%."),
        enrich_test_few_samples_camera_floor_metabolites = paste("This data set has %d biological samples, fewer than",
            "the smallest number (11) at which the tests' error rates were decided; at 6 samples, terms with no link to the",
            "factor were called at the 5 %% level in up to 2.2 %% of cases (terms of the most variable features: up to",
            "0.3 %%), and terms of 5 metabolites, 2 following the factor, were found in 0 %%."),
        enrich_test_few_samples_permutation_metabolites = paste("This data set has %d biological samples, fewer than",
            "the smallest number (11) at which the tests' error rates were decided; at 6 samples, terms with no link to the",
            "factor were called at the 5 %% level in up to 5.0 %% of cases (terms of the most variable features: up to",
            "5.0 %%), and terms of 5 metabolites, 2 following the factor, were found in 0.1 to 0.3 %%."),
        enrich_test_few_samples_gsea_metabolites = paste("This data set has %d biological samples, fewer than the",
            "smallest number (11) at which the tests' error rates were decided; at 6 samples, terms with no link to the",
            "factor were called at the 5 %% level in up to 4.6 %% of cases (33.4 %% when the term's features vary",
            "together; terms of the most variable features: up to 4.2 %%), and terms of 5 metabolites, 2 following the",
            "factor, were found in 0.7 %%."),
        # %d: features used, biological samples, ranked features with a missing value, second features on one identifier.
        enrich_test_counts = paste("Used by the correlation-adjusted test: %d features measured in all %d biological",
            "samples (%d ranked features with an identifier had a missing value and were left out; %d set aside as a second feature on one",
            "identifier)."),
        enrich_test_counts_permutation = paste("Used by the permutation test: %d features measured in all %d biological",
            "samples (%d ranked features with an identifier had a missing value and were left out; %d set aside as a",
            "second feature on one identifier)."),
        # %d: reorderings, biological samples; %s: the smallest p-value; %d: terms tested, the smallest number of terms
        # called together (5.2 step 8, as corrected by AUDIT-KIT-193 A05: BH calls k* terms with p_(k*) <= 0.05 k* / m,
        # and p_(k*) >= p_min, so k* >= m p_min / 0.05).
        enrich_test_permutation_floor = paste("With %d reorderings of %d biological samples no p-value can be below %s;",
            "among the %d terms tested, none can be called at a 5 %% false discovery rate unless at least %d are called",
            "together."),
        # %d: reorderings, biological samples; %s: the smallest p-value, above 0.05 (AUDIT-KIT-191-impl I01).
        enrich_test_permutation_floor_none = paste("With %d reorderings of %d biological samples no p-value can be below",
            "%s, which is above 0.05, so no term can be called at a 5 %% false discovery rate."),
        # %s: seconds; %d: features, biological samples, terms, reorderings (the scripted run, D4 (c)).
        enrich_test_permutation_time = paste("The permutation test is predicted to take about %s seconds (%d features, %d",
            "biological samples, %d terms, %d reorderings); the prediction was measured on a test computer, and this",
            "computer may be slower or faster."),
        enrich_permutations = "Number of random reorderings (permutation test)",
        enrich_permutations_1000 = "1,000 (the number checked on simulated data)",
        enrich_permutations_10000 = "10,000 (smaller p-values possible; not checked separately)",
        # The evidence table beside the selector (D6 (a)); %s: the kind of simulated data.
        enrich_evidence_heading = paste("How each test behaved in a check on simulated %s data with 12 biological",
            "samples (5 %% level)"),
        enrich_evidence_lipids = "No lipid data were simulated; these are the figures for metabolites.",
        enrich_evidence_measure = "Kind of term",
        enrich_evidence_A = "Terms with no link, factor replaced by values unrelated to the data",
        enrich_evidence_B = paste("Terms made only of the most variable features (those the model selects), values",
            "unrelated to the data"),
        enrich_evidence_C = "Terms with no link, main factor",
        enrich_evidence_D = "Terms with no link whose features vary together (correlation 0.3), main factor",
        enrich_evidence_E_genes_proteins = paste("Weaker factors: terms of features the model used, or of features that",
            "vary together with them, largest"),
        enrich_evidence_E_metabolites = "Weaker factors: terms of metabolites the model used, largest",
        enrich_evidence_F = "At least one false call among a result's unrelated terms",
        enrich_evidence_C3 = "Terms of compounds that carry 2 or 3 measured features, no link",
        enrich_evidence_G = "Terms of 10 genes or proteins, half truly following the main factor: found",
        enrich_evidence_H = "The same, 30 features: found",
        enrich_evidence_I = "Terms of 5 metabolites, 2 of them following the main factor: found",
        enrich_evidence_kind_genes_proteins = "gene and protein",
        enrich_evidence_kind_metabolites = "metabolite",
        # The first sentence of `enrich_direction` (%s: the feature, its data set; %d: +1 or -1), for camera results.
        enrich_direction_oriented = paste("Direction: the factor is oriented so that its largest weight (%s in %s) is",
            "positive (multiplied by %d)."),
        enrich_direction_camera = paste("Up: the term's features rise with the factor more than the other features do",
            "on average; Down: they rise less, or fall more, than the other features do on average."),
        # KIT-438 (DRAFT WORDING FOR THE OWNER; WORDING-093 rows K438-*): the co- and anti-regulation tab's own strings (the cell
        # headers, class words, summary sentences, caveats, notices and refusals are KIT-436's, below).
        tab_coregulation = " Co- and anti-regulation",
        step_coregulation = "Co- and anti-regulation",
        cor_view_intro_glyph = paste("Each gene is drawn as a pair of markers: the upper marker is its RNA, the lower marker its",
            "protein. The fill is the log2 fold change on one colour scale for both; a circle means the change was called in that",
            "data set, a square means it was not."),
        cor_view_intro_grid = paste("The columns say what the RNA did and the rows what the protein did (higher, no evidence of",
            "change, or lower). Genes that changed in the same direction are on the diagonal from bottom left to top right; genes",
            "that changed in opposite directions are on the other diagonal."),
        cor_view_intro_source = paste("This view reads each omic's own differential analysis as it was saved from its Summary tab;",
            "nothing is calculated again here."),
        cor_view_not_imported = "Import the omics first: this view reads the import.",
        cor_view_comparison_label = "Comparison",
        cor_view_alpha_label = "Threshold on the adjusted p-value (for both data sets)",
        cor_view_auto_hint = "Leave empty to use the value of the differential analyses.",
        cor_view_limit_label = "Colour limit (log2 fold change)",
        cor_view_factor_label = "Keep only genes with the largest weights on this factor",
        cor_view_factor_none = "No filter",
        # %s: the reason (the filter's own sentence).
        cor_view_factor_unavailable = "The factor filter is not available: %s",
        cor_view_topn_label = "Number of features per data set",
        cor_view_topn_invalid = "The number of features must be a whole number of at least 1.",
        cor_view_centre_label = "Show the genes without evidence in either data set",
        cor_view_apply = "Apply the settings above",
        cor_view_apply_hint = "Changes to the settings above take effect when you press Apply.",
        cor_view_building = "Pairing the genes of the two data sets (once for each import)",
        cor_view_working = "Calculating the view",
        # %s: the cell's header, then %d: the genes of the cell.
        cor_view_header_total = "%s (%d)",
        # %d: the genes drawn, the genes of the cell, the genes of the cell.
        cor_view_header_cap = "first %d of %d shown; all %d are in the table",
        # %d: the genes of the centre cell.
        cor_view_centre_collapsed = "%d genes; tick \"Show the genes without evidence in either data set\" to draw them",
        cor_view_no_webgl = paste("This browser cannot use the faster way of drawing, so a large grid shows the first genes of",
            "each cell only; the table lists all genes."),
        cor_view_colour_title = "log2 fold change",
        # %s: the colour limit.
        cor_view_colour_low = "%s or lower",
        cor_view_colour_high = "%s or higher",
        # %s: the gene; the RNA identifier, log2 fold change, adjusted p-value; the protein group, log2 fold change, adjusted p-value.
        cor_view_hover = "%s<br>RNA %s: log2 fold change %s, adjusted p-value %s<br>Protein group %s: log2 fold change %s, adjusted p-value %s",
        cor_view_search_label = "Search by gene name or identifier",
        cor_view_search_none = "Nothing matches the search.",
        # %d: the rows that match, then %d: all rows.
        cor_view_search_found = "%d of %d rows match; matching genes drawn on the grid are outlined.",
        # %d: the matches outlined, then %d: all the matches.
        cor_view_marks_limited = "The grid outlines the first %d matching genes; the table lists all %d.",
        cor_view_table_heading = "Genes and features",
        cor_view_pick_label = "Choose a gene (the same as clicking it on the grid)",
        # %d: the rows listed.
        cor_view_pick_limited = "The list holds the first %d rows of the table; use the search to narrow it.",
        cor_view_details_heading = "Selected gene",
        cor_view_details_none = "Click a marker on the grid, or choose a gene in the table, to see its details here.",
        cor_view_cell_not_tested = "not tested in both data sets, not drawn",
        cor_view_field_gene = "Gene",
        cor_view_field_match = "Matched through",
        cor_view_field_cell = "Position in the grid",
        cor_view_field_rna = "RNA gene",
        cor_view_field_protein = "Protein group",
        cor_view_field_members = "Protein group members",
        cor_view_field_protein_genes = "Protein gene names",
        cor_view_field_dataset = "Data set",
        cor_view_field_class = "Why it is not drawn",
        # %s: the data set.
        cor_view_field_fc = "%s: log2 fold change",
        cor_view_field_p = "%s: p-value",
        cor_view_field_padj = "%s: adjusted p-value",
        cor_view_field_called = "%s: change called",
        cor_view_field_test = "%s: test",
        cor_view_field_min_change = "%s: smallest change tested for (log2)",
        # %s: the data set, then the factor.
        cor_view_field_weight = "%s: weight on %s",
        cor_view_level_reference = "reference accession",
        cor_view_level_identifier = "identifier",
        cor_view_level_gene_name = "gene name",
        cor_view_level_other_name = "alternative gene name",
        cor_view_called_up = "yes, higher",
        cor_view_called_down = "yes, lower",
        cor_view_called_no = "no",
        cor_view_called_not_tested = "not tested",
        cor_view_col_gene = "Gene",
        cor_view_col_kind = "Position or reason",
        cor_view_col_rna_id = "RNA gene ID",
        cor_view_col_rna_fc = "RNA log2 fold change",
        cor_view_col_rna_padj = "RNA adjusted p-value",
        cor_view_col_protein_id = "Protein group",
        cor_view_col_protein_fc = "Protein log2 fold change",
        cor_view_col_protein_padj = "Protein adjusted p-value",
        cor_view_summary_heading = "Summary",
        cor_view_classes_heading = "Features by pairing",
        cor_view_col_class = "Features",
        cor_view_subset_heading = "Subset chosen by the factor filter",
        cor_view_help_heading = "What this view shows and does not show",
        # The Results tab's sentence in place of the protein-against-RNA sentence, where the view is available.
        cor_view_results_pointer = paste("Each gene's RNA and protein changes for this comparison are compared gene by gene in",
            "the Co- and anti-regulation tab, the last tab of this workflow."),
        # KIT-436 stage B (DRAFT WORDING FOR THE OWNER; WORDING-093 rows K436-*): the co- and anti-regulation view's shared
        # strings, defined with its functions (R/utils_integration_coregulation.R).
        integrationCoregulationTexts()
    )
}

#' The integration GUI's configuration (KIT-138): the shell group only, in the single-omic shell's form, validated by
#' `validateOmicGuiShell`. KIT-140 adds its tab to `tabs`, KIT-063 the Results tab, KIT-142 the Record tab.
#' @return `list(shell, texts)`.
#' @noRd
integrationGuiConfig <- function() {
    texts <- integrationGuiTexts()
    tab <- function(status_key, value, title, icon, step) {
        omicGuiTab(status_key, value, value, paste0("integration_", value), texts[[title]], icon,
            paste0("integration-tab-", value), texts[[step]])
    }
    tabs <- list(
        tab("integration_import", "import", "tab_import", "file-import", "step_import"),
        tab("integration_alignment", "alignment", "tab_alignment", "th", "step_alignment"),
        tab("integration_model", "model", "tab_model", "cubes", "step_model"),
        # KIT-063: the Results tab.
        tab("integration_results", "results", "tab_results", "chart-bar", "step_results"),
        # KIT-141: the Enrichment tab (optional; it opens the Record tab as the Results tab completes).
        tab("integration_enrichment", "enrichment", "tab_enrichment", "project-diagram", "step_enrichment"),
        # KIT-142: the Record tab (the analysis record, the study parameters and the report).
        tab("integration_record", "record", "tab_record", "file-alt", "step_record"))
    bus <- list(state_manager = NULL, tab_status = NULL, integration_scan = NULL, integration_import = NULL,
        integration_alignment = NULL, integration_model = NULL, integration_results = NULL, integration_enrichment = NULL,
        integration_record = NULL)
    # KIT-438: the co- and anti-regulation tab is the last tab (so it is no link of the status chain before the Record tab) and
    # exists only with the option `MultiScholaR.coregulation_view` (default off).
    if (integrationCoregulationViewEnabled()) {
        tabs <- c(tabs, list(tab("integration_coregulation", "coregulation", "tab_coregulation", "th-large", "step_coregulation")))
        bus["integration_coregulation"] <- list(NULL)
    }
    shell <- list(omic_type = "integration", prefix = "integration", testid = "integration",
        label = texts[["workflow_label"]], label_lower = "integration", header_icon = NULL,
        tabset_id = "integration_tabs", tab_style = "icon_in_title", routes = "integration", tabs = tabs,
        bus = bus, bus_registration = "userData")
    validateOmicGuiShell(shell, omicGuiConfigSchema())
    list(shell = shell, texts = texts)
}

#' The home page's Integration tile with the gate on: selectable like an omic (the omics it combines were processed
#' earlier, so no other omic needs to be selected in this session).
#' @noRd
integrationHomeTile <- function(texts = integrationGuiTexts()) {
    testid(
        shiny::div(
            id = "integration_box",
            class = "omic-selection-box",
            onclick = "toggleOmicSelection('integration')",
            shiny::h3(shiny::icon("project-diagram"), texts[["home_tile_title"]]),
            shiny::p(texts[["home_tile_text"]]),
            shiny::p(class = "integration-auto-note", paste("Added because you chose two or more omics. Use it after",
                "the analyses are finished."), shiny::span(class = "msr-before-project", "Click it to leave it out."))
        ),
        "tile-integration"
    )
}

#' The home page's selection script: as it is with the gate off; with the gate on, Integration is selected like an
#' omic and its tile is never disabled. Refused when the script no longer holds the lines it changes.
#' @param script The home page's script.
#' @return The script.
#' @noRd
integrationHomeScript <- function(script) {
    if (!integrationGuiEnabled()) return(script)
    edits <- c("if (omic === 'integration') return; // Integration is auto-enabled" =
            "// Integration is selected like an omic (KIT-138)",
        "if (selectedOmics.length >= 2) {" = "if (true) { // KIT-138: the Integration tile stays enabled",
        # KIT-323 (VAL-708): with two or more omics selected Integration is selected too, unless the user took it off
        # (until the count falls below two); an automatic selection goes when the count falls below two, a manual one stays.
        "var selectedOmics = [];" = "var selectedOmics = []; var integrationAuto = false; var integrationDeclined = false;",
        "// Enable/disable integration based on selection count" = paste(
            "// KIT-323: Integration is on by default with two or more omics",
            "var omicCount = selectedOmics.filter(function(item) { return item !== 'integration'; }).length;",
            "var integrationOn = selectedOmics.includes('integration');",
            "if (omic === 'integration') {",
            "  integrationAuto = false;",
            "  document.getElementById('integration_box').classList.remove('auto');",
            "  integrationDeclined = !integrationOn && omicCount >= 2;",
            "} else if (omicCount >= 2) {",
            "  if (!integrationOn && !integrationDeclined) {",
            "    selectedOmics.push('integration');",
            "    integrationAuto = true;",
            "    document.getElementById('integration_box').classList.add('auto');",
            "    document.getElementById('integration_box').classList.add('selected');",
            "    document.getElementById('integration_selected').checked = true;",
            "    document.getElementById('integration_selected').dispatchEvent(new Event('change'));",
            "  }",
            "} else {",
            "  integrationDeclined = false;",
            "  if (integrationOn && integrationAuto) {",
            "    selectedOmics = selectedOmics.filter(function(item) { return item !== 'integration'; });",
            "    integrationAuto = false;",
            "    document.getElementById('integration_box').classList.remove('selected');",
            "    document.getElementById('integration_selected').checked = false;",
            "    document.getElementById('integration_selected').dispatchEvent(new Event('change'));",
            "  }",
            "}",
            "// Enable/disable integration based on selection count", sep = "\n        "))
    for (from in names(edits)) {
        if (!grepl(from, script, fixed = TRUE)) {
            cli::cli_abort("the home page script no longer holds {.val {from}}", class = "integration_gui_invalid")
        }
        script <- sub(from, edits[[from]], script, fixed = TRUE)
    }
    script
}

#' The "module not available" panel app_server shows for an omic without a module (the integration module with the
#' gate off shows the same panel, so the app is as before).
#' @noRd
integrationGuiUnavailablePanel <- function() {
    shiny::div(
        class = "alert alert-warning",
        shiny::h4("Module not yet implemented"),
        shiny::p(paste("The", "integration", "workflow module is under development."))
    )
}

# ------------------------------------------------------------------------------------------------
# The Import tab: the project scan (KIT-138).
# ------------------------------------------------------------------------------------------------

INTEGRATION_GUI_OMICS <- c("lipidomics", "metabolomics", "proteomics", "transcriptomics")

# The word for what each omic measures, for the Import tab's list of data sets.
INTEGRATION_GUI_NOUNS <- c(proteomics = "proteins", transcriptomics = "genes", lipidomics = "lipids",
    metabolomics = "metabolites")

#' One value of a manifest field read by `jsonlite::read_json(simplifyVector = FALSE)`: NA when absent, null or empty.
#' @noRd
integrationGuiScalar <- function(value) {
    if (is.null(value) || !length(value)) return(NA)
    value <- unlist(value)
    if (!length(value)) NA else value[[1L]]
}

#' The correction for unwanted variation an input names, in words (KIT-138): not applied for a normalised matrix; for
#' a corrected one the declared RUV approach (KIT-129's `ruv_design`), else the approach of earlier versions (its method
#' and replicate sets), then the number of factors, overall or per data set (lipidomics, metabolomics).
#' @param manifest The input's manifest.
#' @param texts `integrationGuiTexts()`.
#' @return One string.
#' @noRd
integrationCorrectionText <- function(manifest, texts = integrationGuiTexts()) {
    correction <- manifest$correction
    # KIT-153: the correction an input names is the omic's (its corrected matrices), whichever matrix a model uses.
    if (!is.list(correction)) return(texts[["correction_none"]])
    design <- integrationGuiScalar(correction$ruv_design)
    method <- integrationGuiScalar(correction$method)
    sets <- integrationGuiScalar(correction$replicate_structure)
    key <- paste0("design_", design)
    text <- if (!is.na(design) && key %in% names(texts)) {
        sprintf(texts[["correction_design"]], texts[[key]])
    } else if (!is.na(method)) {
        method_text <- switch(as.character(method), RUVIII_C_Varying = texts[["method_ruviii_c"]],
            RUVIII = texts[["method_ruviii"]], as.character(method))
        sets_text <- if (identical(sets, "technical_replicates")) texts[["sets_technical_replicates"]] else texts[["sets_group"]]
        sprintf(texts[["correction_legacy"]], method_text, sets_text)
    } else {
        texts[["correction_unknown"]]
    }
    if (is.list(correction$views) && length(correction$views)) {
        per_view <- vapply(correction$views, function(view) {
            assay <- as.character(integrationGuiScalar(view$assay))
            if (isTRUE(as.logical(integrationGuiScalar(view$applied)))) {
                sprintf(texts[["correction_view_applied"]], assay, as.character(integrationGuiScalar(view$k)))
            } else {
                sprintf(texts[["correction_view_not_applied"]], assay)
            }
        }, character(1))
        return(paste0(text, "; ", paste(per_view, collapse = "; ")))
    }
    k <- integrationGuiScalar(correction$ruv_k)
    if (is.na(k)) k <- integrationGuiScalar(correction$k)
    if (!is.na(k)) text <- paste0(text, "; ", sprintf(texts[["correction_k"]], as.character(k)))
    text
}

#' Scan a project's integration folder for the omics' integration inputs (KIT-138). Each omic's folder
#' (`<project>/integration/<omic>/`) is read by the contract's reader (`readIntegrationInput`): a folder without the
#' input is not saved; one the reader refuses is listed with the reader's message; one whose manifest has changed
#' since the import is marked changed. Nothing is written.
#' @param integration_dir The project's integration folder.
#' @param imported The imported manifests' sha256, named by omic (NULL before an import).
#' @param texts `integrationGuiTexts()`.
#' @return `list(dir, omics, views)`: one row per omic folder found (`omic`, `dir`, `status`: `ready`, `changed`,
#'   `not_saved` or `refused`; `reason`, `data_type`, `values`, `correction`, `saved`, `manifest_sha256`) and one row
#'   per data set of a usable omic (`view`, `omic`, `features`, `runs`, `biological_samples`, `groups`).
#' @noRd
integrationScanProject <- function(integration_dir, imported = NULL, texts = integrationGuiTexts()) {
    folders <- file.path(integration_dir, INTEGRATION_GUI_OMICS)
    folders <- folders[dir.exists(folders)]
    omics <- list()
    views <- list()
    for (dir in folders) {
        omic <- basename(dir)
        row <- list(omic = omic, dir = normalizePath(dir, winslash = "/", mustWork = TRUE), status = "ready",
            reason = NA_character_, data_type = NA_character_, values = NA_character_, correction = NA_character_,
            saved = NA_character_, manifest_sha256 = NA_character_, differential = NA_character_)
        manifest_path <- file.path(dir, INTEGRATION_INPUT_MANIFEST)
        if (!file.exists(manifest_path)) {
            row$status <- "not_saved"
            row$reason <- texts[["status_not_saved"]]
            omics[[omic]] <- row
            next
        }
        input <- tryCatch(readIntegrationInput(dir), integration_input_invalid = function(error) error)
        if (inherits(input, "error")) {
            row$status <- "refused"
            row$reason <- conditionMessage(input)
            omics[[omic]] <- row
            next
        }
        manifest <- input$manifest
        row$manifest_sha256 <- digest::digest(file = manifest_path, algo = "sha256")
        if (!is.null(imported) && omic %in% names(imported) && !identical(unname(imported[[omic]]), row$manifest_sha256)) {
            row$status <- "changed"
            row$reason <- texts[["status_changed"]]
        }
        row$data_type <- as.character(integrationGuiScalar(manifest$workflow))
        # KIT-153: every input holds the normalised values; one whose omic applied RUV holds the corrected ones too.
        row$values <- texts[[if (any(vapply(input$views, function(view) isTRUE(view$corrected), logical(1)))) "values_both" else
            "values_normalised"]]
        row$correction <- integrationCorrectionText(manifest, texts)
        row$differential <- as.character(manifest$differential_analysis$status %||% NA_character_)
        written <- as.character(integrationGuiScalar(manifest$written_at))
        row$saved <- if (is.na(written)) NA_character_ else integrationSavedAtText(written, texts)
        omics[[omic]] <- row
        samples <- input$samples
        biological <- manifest$biological_sample_column %||% integrationInputBiologicalSampleColumn(samples,
            integrationGuiScalar(manifest$technical_replicate_column), manifest$sample_id_column)
        biological_count <- if (is.character(biological) && biological %in% names(samples))
            length(unique(samples[[biological]])) else NA_integer_
        group_count <- length(unique(samples[[manifest$group_column]]))
        for (view in names(input$views)) {
            # KIT-147: the reader gives each data set's size; no matrix is read here.
            views[[view]] <- data.frame(view = view, omic = omic, features = input$views[[view]]$rows,
                runs = input$views[[view]]$columns, biological_samples = biological_count, groups = group_count,
                stringsAsFactors = FALSE)
        }
    }
    omic_table <- if (length(omics)) do.call(rbind, lapply(omics, as.data.frame, stringsAsFactors = FALSE)) else
        data.frame(omic = character(), dir = character(), status = character(), reason = character(),
            data_type = character(), values = character(), correction = character(), saved = character(),
            manifest_sha256 = character(), differential = character(), stringsAsFactors = FALSE)
    rownames(omic_table) <- NULL
    view_table <- if (length(views)) do.call(rbind, views) else data.frame(view = character(), omic = character(),
        features = integer(), runs = integer(), biological_samples = integer(), groups = integer(),
        stringsAsFactors = FALSE)
    rownames(view_table) <- NULL
    list(dir = integration_dir, omics = omic_table, views = view_table)
}

#' The scan's omics as the Import tab shows them: one row per omic folder, the headers in words.
#' @noRd
integrationScanDisplay <- function(scan, texts = integrationGuiTexts()) {
    omics <- scan$omics
    status <- vapply(seq_len(nrow(omics)), function(i) switch(omics$status[[i]], ready = texts[["status_ready"]],
        changed = texts[["status_changed"]], not_saved = texts[["status_not_saved"]], texts[["status_refused"]]),
        character(1))
    table <- data.frame(tools::toTitleCase(omics$omic), omics$data_type, omics$values, omics$correction, omics$saved,
        status, stringsAsFactors = FALSE)
    names(table) <- unname(texts[c("col_omic", "col_data_type", "col_values", "col_correction", "col_saved", "col_status")])
    # Only while the co- and anti-regulation tab is offered: whether each saved input holds its differential analysis. The
    # tab reads proteomics and transcriptomics only.
    if (integrationCoregulationViewEnabled()) {
        layout <- integrationLayoutTexts()
        table[[layout[["col_differential"]]]] <- vapply(seq_len(nrow(omics)), function(i) {
            if (!omics$omic[[i]] %in% c("proteomics", "transcriptomics")) return(layout[["da_not_used"]])
            if (is.na(omics$correction[[i]])) return("")
            key <- switch(omics$differential[[i]] %||% "", current = "da_included", none = "da_not_run",
                stale = "da_out_of_date", "da_not_included")
            layout[[key]]
        }, character(1))
    }
    table
}

#' The data sets of the omics an import can take: those of the omics marked ready, or changed since the import (a new
#' import is the remedy).
#' @noRd
integrationScanReadyViews <- function(scan) {
    ready <- scan$omics$omic[scan$omics$status %in% c("ready", "changed")]
    scan$views[scan$views$omic %in% ready, , drop = FALSE]
}

#' The import a selection asks for (KIT-138): the folders of the omics with a selected data set and the selected data
#' sets in the scan's order. Refused in words (`integration_refused`): a data set of an omic not ready, fewer than two
#' omics (D7), fewer than two data sets.
#' @param scan `integrationScanProject()`'s value.
#' @param selected The selected data sets.
#' @return `list(dirs, omics, views)`.
#' @noRd
integrationImportRequest <- function(scan, selected, texts = integrationGuiTexts()) {
    selected <- unique(as.character(selected))
    ready <- integrationScanReadyViews(scan)
    refuse <- function(message, class) integrationRefuse(message, c(class, "integration_gui_refusal"))
    if (!all(selected %in% ready$view)) refuse(texts[["import_need_ready"]], "integration_input_not_ready")
    views <- ready$view[ready$view %in% selected]
    omics <- unique(ready$omic[ready$view %in% views])
    if (length(omics) < 2L) refuse(sprintf(texts[["import_need_two_omics"]], length(omics)), "integration_too_few_omics")
    if (length(views) < 2L) refuse(sprintf(texts[["import_need_two_views"]], length(views)), "integration_too_few_views")
    list(dirs = scan$omics$dir[match(omics, scan$omics$omic)], omics = omics, views = views)
}

#' Commit an import on the integration store (KIT-138): `importIntegrationInputs` on the folders, then the summary the
#' tabs read (the state's reference, the omics, the selected data sets in the state's order, the manifests' sha256 and
#' the counts).
#' @param manager The integration store (`newIntegrationStateOwner`).
#' @param request `integrationImportRequest()`'s value.
#' @return The import's summary.
#' @noRd
integrationCommitImport <- function(manager, request) {
    reference <- importIntegrationInputs(manager, request$dirs)
    # KIT-149 (audit ENG-05): the names, the design and the manifests only; no data set is read.
    object <- integrationImportedObject(manager, fields = c("design_matrix", "inputs"))
    views <- names(object@views)[names(object@views) %in% request$views]
    design <- object@design_matrix
    view_omics <- unlist(unname(lapply(object@inputs, function(entry) stats::setNames(rep(entry$omic, length(entry$views)),
        entry$views))))
    used <- design$omic %in% unique(view_omics[views])
    list(reference = reference, omics = names(object@inputs), views = views, manifests = integrationStateManifests(object),
        runs = sum(used), biological_samples = length(unique(design$biological_sample[used])), committed_at = Sys.time())
}

#' The imported inputs state, every field hydrated, or (KIT-149, audit ENG-05) only the named fields: the data sets
#' left unread are zero-row prototypes that keep their names and columns.
#' @param manager The integration store.
#' @param fields TRUE (every field), or the fields to read (`readWorkflowExecutionComponents`).
#' @noRd
integrationImportedObject <- function(manager, fields = TRUE) {
    withWorkflowStateScope(manager, function() {
        source <- getWorkflowStateReference(manager, INTEGRATION_INPUTS_STATE)
        readWorkflowExecutionComponents(manager, source, fields = fields)
    })
}

# The fields the Sample Matching tab's preview reads (KIT-149, audit ENG-05): every field but the data sets, whose
# values the preview reads in row pages (`integrationAlignmentPreview(manager = )`).
INTEGRATION_PREVIEW_FIELDS <- c("features", "design_matrix", "inputs")

# ------------------------------------------------------------------------------------------------
# The Sample Matching tab (KIT-139).
# ------------------------------------------------------------------------------------------------

#' The sample-matching preview of the imported data sets (KIT-139): the model layer's alignment
#' (`integrationAlignViews`) under the parameters as resolved for the selected data sets (the provisional defaults of
#' `integrationMofaParameterSpec`, never set here), with its facts counted for the tab. The few-samples warning (D7)
#' is kept as a note, not raised. Refused (`integration_refused`): an input changed since the import, fewer than two
#' data sets, no shared biological sample, a sample in two groups.
#' @param object The imported inputs state (`integrationImportedObject`).
#' @param views The selected data sets.
#' @param match NULL, or the user's sample match table as uploaded (KIT-063 item A): checked and applied as the model
#'   applies it; a table that gives no run another biological sample changes nothing.
#' @param manager KIT-149 (audit ENG-05): the integration store, whose data sets are then read in row pages
#'   (`integrationStateViewPages`; `object` needs only `INTEGRATION_PREVIEW_FIELDS`); NULL reads them from `object`,
#'   hydrated. Either way the alignment is the model's without its values (`integrationAlignViewsPartitioned(values =
#'   FALSE)`): the counts and the sample table of `integrationAlignViews`, `aligned$views` NULL.
#' @return `list(parameters, aligned, few_samples, keys, views, replicates, all_samples, match)`; `match` is the
#'   match's check (`integrationResolveSampleMatch`) or NULL.
#' @noRd
integrationAlignmentPreview <- function(object, views, match = NULL, manager = NULL) {
    integrationAssertInputsCurrent(object)
    parameters <- integrationResolveMofaParameters(object, if (is.null(match)) list(views = views) else
        list(views = views, sample_match_table = match))
    checked <- if (!is.null(match)) integrationResolveSampleMatch(object, match)
    few <- FALSE
    pages <- if (is.null(manager)) integrationObjectViewPages(object) else
        integrationStateViewPages(manager, withWorkflowStateScope(manager, function() {
            getWorkflowStateReference(manager, INTEGRATION_INPUTS_STATE)
        }))
    aligned <- withCallingHandlers(integrationAlignViewsPartitioned(object, parameters, pages, values = FALSE),
        integration_few_samples = function(warning) {
        few <<- TRUE
        invokeRestart("muffleWarning")
    })
    design <- integrationApplySampleMatch(object@design_matrix, parameters$sample_match_table)
    view_omic <- unlist(unname(lapply(object@inputs, function(entry) stats::setNames(rep(entry$omic, length(entry$views)),
        entry$views))))
    all_samples <- character()
    replicates <- do.call(rbind, lapply(parameters$views, function(view) {
        runs <- names(object@views[[view]])[-1L]
        rows <- design[design$omic == view_omic[[view]] & design$run %in% runs, , drop = FALSE]
        all_samples <<- union(all_samples, rows$biological_sample)
        per_sample <- table(rows$biological_sample)
        standards <- sum(integrationInternalStandards(object@features[[view]]))
        data.frame(view = view, omic = view_omic[[view]], runs = length(runs), biological_samples = length(per_sample),
            repeated = sum(per_sample > 1L), standards = standards, stringsAsFactors = FALSE)
    }))
    keys <- data.frame(omic = names(object@inputs), column = vapply(object@inputs, function(entry)
        as.character(entry$biological_sample_column), character(1)), stringsAsFactors = FALSE, row.names = NULL)
    out <- list(parameters = parameters, aligned = aligned, few_samples = few, keys = keys, views = parameters$views,
        replicates = replicates, all_samples = length(all_samples))
    # KIT-260 (VAL-241): the marked rows named per data set (OD-4 (a)), and those the stored pattern matched through the
    # alternatives the corrected MS-DIAL default removed (OD-3 (a)).
    out$standard_names <- integrationInternalStandardNames(object, parameters$views)
    out$standard_legacy <- integrationInternalStandardLegacy(object, parameters$views)
    if (!is.null(checked)) out$match <- checked
    # Samples an input left out because of their sample type, and samples a saved input holds although its design marks
    # them. Added only where there are any.
    left <- integrationLeftOutSamples(object@inputs, design, view_omic[parameters$views])
    if (nrow(left)) out$left_out <- left
    held <- integrationHeldMarkedSamples(object@inputs, unique(view_omic[parameters$views]))
    if (nrow(held)) out$held_marked <- held
    out
}

#' A sample type as the Sample Matching tab writes it.
#' @noRd
integrationSampleTypeWords <- function(types) ifelse(types == "qc", "QC", types)

#' The samples the omics' inputs left out because of their sample type (the manifests' `left_out_samples`).
#' @param inputs The integration object's `inputs`. @param design The object's design, matched. @param omics The omics of
#'   the preview's data sets.
#' @return A data frame: omic, biological_sample, sample_type and `kept_in`, the other omics whose input has a run for the
#'   same biological sample (titles, "" where none).
#' @noRd
integrationLeftOutSamples <- function(inputs, design, omics) {
    omics <- unique(unname(omics))
    rows <- do.call(rbind, lapply(inputs, function(entry) {
        if (!entry$omic %in% omics) return(NULL)
        do.call(rbind, lapply(entry$manifest$left_out_samples, function(sample) data.frame(omic = entry$omic,
            biological_sample = as.character(sample$biological_sample), sample_type = as.character(sample$sample_type),
            stringsAsFactors = FALSE)))
    }))
    if (is.null(rows)) return(data.frame(omic = character(), biological_sample = character(), sample_type = character(),
        kept_in = character(), stringsAsFactors = FALSE))
    rows <- unique(rows)
    rownames(rows) <- NULL
    rows$kept_in <- vapply(seq_len(nrow(rows)), function(i) {
        kept <- design$omic[design$biological_sample == rows$biological_sample[[i]]]
        paste(tools::toTitleCase(setdiff(intersect(omics, kept), rows$omic[[i]])), collapse = ", ")
    }, character(1))
    rows
}

#' The samples a saved input holds although the design kept with it marks them as not ordinary samples (an input written
#' before these were left out). An input whose design has no sample type column says nothing, and names are not read.
#' @return A data frame: omic, run.
#' @noRd
integrationHeldMarkedSamples <- function(inputs, omics) {
    rows <- do.call(rbind, lapply(inputs, function(entry) {
        samples <- entry$samples
        if (!entry$omic %in% omics || !OMICS_SAMPLE_ROLE_COLUMN %in% names(samples)) return(NULL)
        marked <- tolower(trimws(as.character(samples[[OMICS_SAMPLE_ROLE_COLUMN]]))) %in%
            c(setdiff(OMICS_SAMPLE_ROLES, "sample"), "pool")
        if (!any(marked)) return(NULL)
        data.frame(omic = entry$omic, run = as.character(samples[[entry$manifest$sample_id_column]])[marked],
            stringsAsFactors = FALSE)
    }))
    if (is.null(rows)) data.frame(omic = character(), run = character(), stringsAsFactors = FALSE) else rows
}

#' Read a sample match table the user uploaded (KIT-063 item A): tab-separated, as the tab's download writes it, every
#' column read as text. Refused in words (`integration_sample_match_invalid`) when the file cannot be read as a table.
#' @param path The uploaded file.
#' @return A data frame.
#' @noRd
integrationReadSampleMatch <- function(path) {
    unreadable <- function(error) integrationRefuse(sprintf("the sample match file cannot be read as a tab-separated table: %s",
        conditionMessage(error)), "integration_sample_match_invalid")
    # UX review G2-11: UTF-8, UTF-16 (Excel's "Unicode Text") and Windows-1252 (Excel's "Text (Tab delimited)" on
    # Windows) are read; anything else is not a plain text table. That refusal is raised outside tryCatch, which would
    # otherwise catch it as an unreadable file.
    utf8 <- tryCatch(integrationUploadedText(readBin(path, "raw", n = file.size(path))), error = unreadable)
    if (is.na(utf8)) integrationGuiRefuse(integrationGuiTexts()[["match_not_text"]], "integration_sample_match_invalid")
    tryCatch({
        plain <- tempfile(fileext = ".tsv")
        on.exit(unlink(path.expand(as.character(plain)), expand = FALSE), add = TRUE)
        writeBin(charToRaw(utf8), plain)
        utils::read.delim(plain, colClasses = "character", check.names = FALSE, na.strings = character(),
            stringsAsFactors = FALSE, quote = "", comment.char = "",
            # Marked as UTF-8: the matching sorts by the radix method, which stops on unmarked accented text.
            encoding = "UTF-8")
    }, error = unreadable)
}

#' The names with non-ASCII characters in an uploaded table that was read as Windows-1252 only because it is not Unicode
#' (audit M2): a guess, so the user is shown what was read. None for a Unicode or plain ASCII file.
#' @param path The uploaded file. @param table `integrationReadSampleMatch(path)`.
#' @noRd
integrationGuessedNames <- function(path, table) {
    bytes <- readBin(path, "raw", n = file.size(path))
    mark <- as.integer(utils::head(bytes, 2L))
    if (identical(mark, c(255L, 254L)) || identical(mark, c(254L, 255L)) || validUTF8(rawToChar(bytes))) return(character())
    names <- unique(as.character(unlist(table, use.names = FALSE)))
    names[grepl("[^\\x01-\\x7f]", names, perl = TRUE)]
}

#' The uploaded file's bytes as UTF-8 text without a byte-order mark (UX review G2-11): UTF-16 by its byte-order mark,
#' else UTF-8 when valid, else Windows-1252.
#' @return One string, or NA when the bytes are not text.
#' @noRd
integrationUploadedText <- function(bytes) {
    mark <- as.integer(utils::head(bytes, 2L))
    text <- if (identical(mark, c(255L, 254L)) || identical(mark, c(254L, 255L))) {
        iconv(list(bytes[-(1:2)]), if (mark[[1L]] == 255L) "UTF-16LE" else "UTF-16BE", "UTF-8")
    } else if (!any(bytes == as.raw(0L))) {
        plain <- rawToChar(bytes)
        if (validUTF8(plain)) plain else iconv(plain, "windows-1252", "UTF-8")
    } else {
        NA_character_
    }
    if (is.na(text)) NA_character_ else sub("^\xef\xbb\xbf", "", text, useBytes = TRUE)
}

#' What an uploaded sample match does, in words (KIT-063 item A): runs given another biological sample, and the rows
#' that name nothing the import has (ignored), with their counts.
#' @param report `integrationResolveSampleMatch()$report`.
#' @return A character vector.
#' @noRd
integrationSampleMatchFacts <- function(report, texts = integrationGuiTexts()) {
    facts <- if (report$runs_changed > 0L) sprintf(texts[["match_changed"]], report$runs_changed) else texts[["match_unchanged"]]
    ignored <- c(match_unknown_omics = report$unknown_omics, match_unknown_runs = report$unknown_runs,
        match_unknown_names = report$unknown_names, match_rows_empty = report$rows_empty)
    for (key in names(ignored)) if (ignored[[key]] > 0L) facts <- c(facts, sprintf(texts[[key]], ignored[[key]]))
    unname(facts)
}

#' Save the confirmed sample match beside the integration design (KIT-063 item A): the runs it gives another
#' biological sample, tab-separated.
#' @param match The canonical match.
#' @param dir The folder.
#' @return The file's path.
#' @noRd
integrationSaveSampleMatch <- function(match, dir) {
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    path <- file.path(dir, "integration_sample_match.tsv")
    vroom::vroom_write(as.data.frame(match, stringsAsFactors = FALSE), path, delim = "\t", na = "NA", progress = FALSE)
    path
}

#' MOFA2's own check of the number of factors against the number of samples (VAL-1214), the one `MOFA2::prepare_mofa`
#' makes (1.22.0, R/prepare_mofa.R): when the samples (the app passes no sample groups, so one group of all the biological
#' samples in the model) are fewer than four per factor, MOFA2 warns and names `floor(samples / 4)` as the most it advises.
#' MOFA2 gives that warning after training starts; this gives the same condition before it.
#' @param samples The biological samples that enter the model.
#' @param factors The number of factors asked for.
#' @return NULL when MOFA2 would not warn; else `list(samples, factors, limit)`.
#' @noRd
integrationFactorSampleLimit <- function(samples, factors) {
    if (length(samples) != 1L || length(factors) != 1L) return(NULL)
    samples <- suppressWarnings(as.integer(samples))
    factors <- suppressWarnings(as.integer(factors))
    if (anyNA(c(samples, factors)) || samples >= 4L * factors) return(NULL)
    list(samples = samples, factors = factors, limit = as.integer(floor(samples / 4)))
}

#' The facts the Sample Matching tab states, in words, each from the preview's counts and the parameter's value (so a
#' changed default changes the sentence, not a hard-coded rule).
#' @param preview `integrationAlignmentPreview()`'s value.
#' @return A character vector.
#' @noRd
integrationAlignmentFacts <- function(preview, texts = integrationGuiTexts()) {
    parameters <- preview$parameters
    summary <- preview$aligned$view_summary
    text <- function(prefix, value) texts[[paste0(prefix, value)]]
    # Counted over the union of the data sets' biological samples, whichever rule keeps them.
    total <- preview$all_samples
    missing <- total - preview$aligned$shared_samples
    # KIT-240 r1.4 (AUDIT-KIT-240-impl I02): the rule the alignment applied, over the kept samples, as the Methods says.
    kept <- nrow(preview$aligned$samples)
    min_observed <- integrationMinObserved(parameters, kept)
    facts <- c(sprintf(texts[["fact_samples"]], total, preview$aligned$shared_samples),
        sprintf(text("fact_missing_", parameters$missing_samples), missing))
    for (i in seq_len(nrow(preview$replicates))) {
        row <- preview$replicates[i, ]
        facts <- c(facts, if (row$repeated == 0L) sprintf(texts[["fact_replicates_single"]], row$view, row$runs) else
            sprintf(text("fact_replicates_", parameters$technical_replicates), row$view, row$runs,
                row$biological_samples, row$repeated))
        if (row$standards > 0L) {
            facts <- c(facts, sprintf(text("fact_standards_", parameters$internal_standards), row$view, row$standards))
            # KIT-260 (OD-4 (a)): which rows, "display name (identifier)".
            named <- preview$standard_names[[row$view]]
            if (length(named)) facts <- c(facts, sprintf(omicGuiItsdTexts()[["integration_names"]], row$view, paste(named, collapse = "; ")))
        }
        sparse <- summary$sparse_dropped[summary$view == row$view]
        if (length(sparse) && sparse > 0L) facts <- c(facts, if (sparse == 1L) sprintf(texts[["fact_sparse_one"]], row$view, min_observed, kept) else
            sprintf(texts[["fact_sparse"]], row$view, sparse, min_observed, kept))
    }
    # KIT-260 (OD-3 (a)): the note, only where marked rows were matched through the removed alternatives.
    note <- omicsItsdLegacyNote(preview$standard_legacy, unit = "data set")
    if (!is.null(note)) facts <- c(facts, note)
    unname(facts)
}

#' The Sample Matching tab's table of data sets: runs, biological samples, internal standards removed, features left
#' out and used.
#' @noRd
integrationAlignmentViewTable <- function(preview, texts = integrationGuiTexts()) {
    summary <- preview$aligned$view_summary
    replicates <- preview$replicates[match(summary$view, preview$replicates$view), , drop = FALSE]
    table <- data.frame(summary$view, replicates$runs, replicates$biological_samples, summary$internal_standards_dropped,
        summary$sparse_dropped, summary$features_model, stringsAsFactors = FALSE)
    names(table) <- unname(texts[c("col_view", "col_runs", "col_biological_samples", "col_standards_removed",
        "col_sparse", "col_features_used")])
    table
}

#' The Sample Matching tab's sample table: one row per biological sample, its group, the number of data sets it is
#' measured in, and per data set the runs it comes from or "missing" (D4).
#' @noRd
integrationAlignmentSampleTable <- function(preview, texts = integrationGuiTexts()) {
    samples <- preview$aligned$samples
    table <- data.frame(samples$biological_sample, samples$group, samples$views_present, stringsAsFactors = FALSE)
    names(table) <- unname(texts[c("col_sample", "col_group", "col_views_present")])
    # VAL-1206 APP-01: the declared batch beside the group, when one is declared.
    if ("batch" %in% names(samples)) {
        table[[texts[["col_batch"]]]] <- samples$batch
        table <- table[c(1:2, ncol(table), 3:(ncol(table) - 1L))]
    }
    view_omic <- stats::setNames(preview$replicates$omic, preview$replicates$view)
    left <- preview$left_out
    for (view in preview$views) {
        runs <- samples[[paste0(view, "_runs")]]
        table[[view]] <- ifelse(nzchar(runs), gsub(";", ", ", runs, fixed = TRUE), texts[["cell_missing"]])
        here <- left[left$omic %in% view_omic[view], , drop = FALSE]
        at <- match(samples$biological_sample, here$biological_sample)
        marked <- !nzchar(runs) & !is.na(at)
        table[[view]][marked] <- sprintf(texts[["cell_left_out"]], integrationSampleTypeWords(here$sample_type[at[marked]]))
    }
    table
}

# How many entries a pairing warning lists before it says how many more there are (UX review G1-12; the table holds all).
INTEGRATION_PAIRING_LISTED <- 12L

#' What can be seen to be doubtful in the pairing of samples across omics (UX review G1-12). Display only: the pairing
#' itself is the preview's. Three checks on the preview's sample table: a sample with no run in an omic; one run name in
#' different rows of two omics; group names that differ only in capitals, spaces or punctuation where at least one of
#' them has no run in some omic (groups that are each measured in every omic are taken as two real groups, such as
#' doses 1.5 and 15).
#' @param preview `integrationAlignmentPreview()`'s value.
#' @return `list(missing, run_names, spelled, missing_samples, samples)`: the sentences of each check's entries
#'   (character, empty when none), the number of samples missing in at least one omic and the number of samples.
#' @noRd
integrationPairingChecks <- function(preview, texts = integrationGuiTexts()) {
    samples <- preview$aligned$samples
    view_omic <- stats::setNames(preview$replicates$omic, preview$replicates$view)
    omics <- unique(unname(view_omic[preview$views]))
    ids <- as.character(samples$biological_sample)
    runs <- stats::setNames(lapply(omics, function(omic) {
        views <- preview$views[view_omic[preview$views] == omic]
        lapply(seq_along(ids), function(i) {
            found <- unlist(lapply(views, function(view) {
                value <- as.character(samples[[paste0(view, "_runs")]][[i]])
                if (!is.na(value) && nzchar(value)) strsplit(value, ";", fixed = TRUE)[[1L]]
            }))
            unique(as.character(found))
        })
    }), omics)
    title <- tools::toTitleCase(omics)
    # A sample an omic left out because of its sample type is not missing from it.
    left <- preview$left_out
    lacking <- lapply(omics, function(omic) {
        setdiff(ids[lengths(runs[[omic]]) == 0L], left$biological_sample[left$omic %in% omic])
    })
    missing <- unlist(lapply(seq_along(omics), function(k) if (length(lacking[[k]])) {
        sprintf(texts[["pairing_missing_omic"]], title[[k]], paste(lacking[[k]], collapse = ", "))
    }))
    long <- do.call(rbind, lapply(seq_along(omics), function(k) data.frame(omic = rep(title[[k]], sum(lengths(runs[[k]]))),
        run = as.character(unlist(runs[[k]])), sample = rep(ids, lengths(runs[[k]])), stringsAsFactors = FALSE)))
    run_names <- character()
    for (run in unique(long$run[duplicated(long$run)])) {
        at <- long[long$run == run, ]
        other <- which(at$sample != at$sample[[1L]] & at$omic != at$omic[[1L]])
        if (length(other)) {
            run_names <- c(run_names, sprintf(texts[["pairing_run_name_item"]], run, at$omic[[1L]], at$sample[[1L]],
                at$omic[[other[[1L]]]], at$sample[[other[[1L]]]]))
        }
    }
    # Audit N4: group names that differ only in capitals, spaces or punctuation are two groups to the pairing. Asked only
    # when one of them is absent from an omic.
    group <- as.character(samples$group)
    groups <- unique(group)
    groups <- groups[!is.na(groups) & nzchar(groups)]
    plain <- tolower(gsub("[^[:alnum:]]+", "", groups))
    absent <- vapply(groups, function(name) {
        any(vapply(lacking, function(without) all(ids[group %in% name] %in% without), logical(1)))
    }, logical(1))
    doubtful <- Filter(function(key) any(absent[plain == key]), unique(plain[duplicated(plain)]))
    spelled <- vapply(doubtful, function(key) paste(groups[plain == key], collapse = ", "), character(1))
    left_out <- character()
    if (!is.null(left)) {
        for (part in split(left, list(left$omic, left$sample_type, left$kept_in), drop = TRUE, sep = "\r")) {
            values <- list(tools::toTitleCase(part$omic[[1L]]), paste(part$biological_sample, collapse = ", "),
                integrationSampleTypeWords(part$sample_type[[1L]]))
            left_out <- c(left_out, if (nzchar(part$kept_in[[1L]]))
                do.call(sprintf, c(list(texts[["pairing_left_out_kept_item"]]), values, part$kept_in[[1L]])) else
                do.call(sprintf, c(list(texts[["pairing_left_out_item"]]), values)))
        }
    }
    held <- preview$held_marked
    held_items <- if (!is.null(held)) vapply(unique(held$omic), function(omic) sprintf(texts[["pairing_held_item"]],
        tools::toTitleCase(omic), paste(held$run[held$omic == omic], collapse = ", ")), character(1))
    list(missing = as.character(missing), run_names = run_names, spelled = unname(spelled),
        missing_samples = length(unique(unlist(lacking))), samples = length(ids), left_out = left_out,
        held = as.character(unname(held_items)))
}

#' The pairing warnings on screen (UX review G1-12), or NULL when the checks find nothing.
#' @noRd
integrationPairingWarningsUi <- function(preview, texts = integrationGuiTexts()) {
    checks <- integrationPairingChecks(preview, texts)
    box <- function(sentence, items) {
        if (!length(items)) return(NULL)
        if (length(items) > INTEGRATION_PAIRING_LISTED) {
            items <- c(items[seq_len(INTEGRATION_PAIRING_LISTED)],
                sprintf(texts[["pairing_more"]], length(items) - INTEGRATION_PAIRING_LISTED))
        }
        shiny::div(class = "alert alert-warning", role = "status", shiny::p(sentence),
            do.call(shiny::tags$ul, lapply(items, shiny::tags$li)))
    }
    shiny::tagList(box(texts[["pairing_held"]], checks$held), box(texts[["pairing_left_out"]], checks$left_out),
        box(if (checks$missing_samples == 1L) sprintf(integrationLayoutTexts()[["pairing_missing_one"]], checks$samples) else
            sprintf(texts[["pairing_missing"]], checks$missing_samples, checks$samples), checks$missing),
        box(texts[["pairing_run_name"]], checks$run_names), box(texts[["pairing_group_spelling"]], checks$spelled))
}

#' A refusal of the sample matching in words: the tab's own sentence for the refusals it names (KIT-139: no shared
#' sample, fewer than two data sets, a changed input), the plain sentence of the refusal's class for the others
#' (KIT-140, `integrationRefusalText`). The check's own message is the refusal's detail, shown apart.
#' @param condition The `integration_refused` condition.
#' @param views The selected data sets.
#' @noRd
integrationAlignmentRefusal <- function(condition, views, texts = integrationGuiTexts()) {
    reason <- if (inherits(condition, "integration_no_shared_samples")) {
        sprintf(texts[["refuse_no_shared"]], paste(views, collapse = ", "))
    } else if (inherits(condition, "integration_too_few_views")) {
        sprintf(texts[["refuse_too_few_views"]], length(views))
    } else if (inherits(condition, "integration_input_stale")) {
        texts[["refuse_changed"]]
    } else {
        integrationRefusalText(condition, texts)$sentence
    }
    sprintf(texts[["align_refused"]], reason)
}

# ------------------------------------------------------------------------------------------------
# Refusals in plain words (KIT-140): the GUI's sentence by the refusal's condition class. The classes and the messages
# the checks raise are unchanged (tests and records rely on them); the message is kept as the refusal's detail.
# ------------------------------------------------------------------------------------------------

#' The plain sentence of each refusal class the integration tabs can meet, in the order they are looked up (a refusal
#' carries its own class and `integration_refused`).
#' @noRd
INTEGRATION_GUI_REFUSALS <- c(
    integration_input_invalid = "refusal_input_invalid",
    integration_input_stale = "refusal_input_stale",
    integration_input_duplicate = "refusal_input_duplicate",
    integration_too_few_omics = "refusal_too_few_omics",
    integration_too_few_views = "refusal_too_few_views",
    integration_inputs_missing = "refusal_inputs_missing",
    integration_no_shared_samples = "refusal_no_shared",
    integration_group_conflict = "refusal_group_conflict",
    integration_view_empty = "refusal_view_empty",
    integration_input_matrix_unavailable = "refusal_input_matrix_unavailable",
    integration_parameters_invalid = "refusal_parameters_invalid",
    integration_mofa_unavailable = "refusal_mofa_unavailable",
    integration_sample_match_invalid = "refusal_sample_match_invalid")

#' A refusal in words: a sentence the tab wrote itself (`integration_gui_refusal`) as it is; any other refusal as the
#' plain sentence of its class, the check's own message as its detail.
#' @param condition The condition.
#' @param texts `integrationGuiTexts()`.
#' @return `list(sentence, detail)`; `detail` NULL for the tab's own sentences.
#' @noRd
integrationRefusalText <- function(condition, texts = integrationGuiTexts()) {
    if (inherits(condition, "integration_gui_refusal")) return(list(sentence = conditionMessage(condition), detail = NULL))
    # UX review G2-28: an enrichment refusal carries its own plain sentence; its message (the sentence and a short detail)
    # stays the technical detail when it says more.
    own <- condition[["sentence"]]
    if (inherits(condition, "integration_enrichment_refused") && is.character(own) && length(own) == 1L && nzchar(own)) {
        message <- conditionMessage(condition)
        return(list(sentence = own, detail = if (!identical(message, own)) message))
    }
    known <- names(INTEGRATION_GUI_REFUSALS)[vapply(names(INTEGRATION_GUI_REFUSALS), function(class) inherits(condition, class),
        logical(1))]
    key <- if (length(known)) INTEGRATION_GUI_REFUSALS[[known[[1L]]]] else "refusal_other"
    list(sentence = texts[[key]], detail = conditionMessage(condition))
}

#' Refuse with one of the tab's own sentences (KIT-140): a plain condition, so that the sentence reaches the screen
#' exactly as written (no console formatting); classed `integration_gui_refusal` and `integration_refused`.
#' @param sentence The sentence.
#' @param class The refusal's own class.
#' @noRd
integrationGuiRefuse <- function(sentence, class) {
    stop(structure(class = c(class, "integration_gui_refusal", "integration_refused", "error", "condition"),
        list(message = sentence, call = NULL)))
}

#' A refusal on screen: the sentence, and the check's message under a collapsed "Technical detail" line.
#' @param sentence The sentence.
#' @param detail The check's message, or NULL.
#' @param class The box's class.
#' @noRd
integrationRefusalUi <- function(sentence, detail = NULL, class = "alert alert-danger", texts = integrationGuiTexts()) {
    # UX review G5-20: a refusal is announced as an alert, any other box as a status.
    shiny::div(class = class, role = if (grepl("alert-danger", class, fixed = TRUE)) "alert" else "status", shiny::p(sentence),
        if (!is.null(detail) && length(detail) && nzchar(detail)) {
            shiny::tags$details(shiny::tags$summary(texts[["technical_detail"]]), shiny::tags$code(detail))
        })
}

#' Save a confirmed table: the design and, with an uploaded match, the match, both or neither (audit N1). Each is written
#' beside its place first; when one cannot be moved into place, the other goes back to what it was. A table confirmed
#' without a match keeps an earlier match file under another name (`integration_sample_match_earlier.tsv`), so that the
#' folder does not show a match that is not in use.
#' @param samples The aligned sample table. @param match The canonical match, or NULL. @param dir The folder.
#' @return `list(design, sample_match)`; a failure is signalled as `integration_file_not_saved` with the file's name.
#' @noRd
integrationSaveConfirmed <- function(samples, match, dir) {
    failed <- function(file, message) {
        stop(structure(class = c("integration_file_not_saved", "error", "condition"),
            list(message = message, call = NULL, file = file)))
    }
    writing <- "integration_design.tsv"
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    staging <- tempfile(".writing-", tmpdir = dir)
    on.exit(unlink(path.expand(as.character(staging)), recursive = TRUE, expand = FALSE), add = TRUE)
    written <- tryCatch({
        written <- integrationSaveDesign(samples, staging)
        if (!is.null(match)) {
            writing <- "integration_sample_match.tsv"
            written <- c(written, integrationSaveSampleMatch(match, staging))
        }
        written
    }, error = function(error) failed(writing, conditionMessage(error)))
    targets <- file.path(dir, basename(written))
    for (target in targets) if (dir.exists(target)) failed(basename(target), "a folder stands where the file goes")
    old <- paste0(written, ".old")
    had <- file.exists(targets)
    for (i in which(had)) {
        if (!file.copy(targets[[i]], old[[i]])) failed(basename(targets[[i]]), "the earlier file cannot be read")
    }
    for (i in seq_along(written)) {
        if (!suppressWarnings(file.rename(written[[i]], targets[[i]]))) {
            for (j in seq_len(i - 1L)) {
                if (had[[j]]) file.copy(old[[j]], targets[[j]], overwrite = TRUE) else unlink(path.expand(as.character(targets[[j]])), expand = FALSE)
            }
            failed(basename(targets[[i]]), "the file cannot be replaced")
        }
    }
    stale <- file.path(dir, "integration_sample_match.tsv")
    if (is.null(match) && file.exists(stale) &&
        !suppressWarnings(file.rename(stale, file.path(dir, "integration_sample_match_earlier.tsv")))) {
        for (j in seq_along(targets)) {
            if (had[[j]]) file.copy(old[[j]], targets[[j]], overwrite = TRUE) else unlink(path.expand(as.character(targets[[j]])), expand = FALSE)
        }
        failed(basename(stale), "the earlier file cannot be set aside")
    }
    list(design = targets[[1L]], sample_match = if (length(targets) > 1L) targets[[2L]])
}

#' Save the confirmed sample table as the integration design (KIT-139): the aligned sample table, tab-separated, in the
#' integration results' inputs folder.
#' @param samples The aligned sample table (`integrationAlignViews()$samples`).
#' @param dir The folder.
#' @return The file's path.
#' @noRd
integrationSaveDesign <- function(samples, dir) {
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    path <- file.path(dir, "integration_design.tsv")
    vroom::vroom_write(samples, path, delim = "\t", na = "NA", progress = FALSE)
    path
}

#' Whether the model shown was trained on another sample table than the one confirmed now (UX review G1-23), and the
#' step bar with it: the Model and Results steps open again and Enrichment and Record close; a table confirmed as the model
#' has it (or a model trained on the confirmed table) gives the steps back. Called where the confirmed table or the model
#' changes.
#' @param workflow_data The integration bus.
#' @return Nothing; sets `workflow_data$integration_model_stale`.
#' @noRd
integrationMarkStaleModel <- function(workflow_data) {
    shiny::isolate({
        trained <- workflow_data$integration_model$samples
        confirmed <- workflow_data$integration_alignment$samples
        stale <- !is.null(trained) && !is.null(confirmed) && !identical(trained, confirmed)
        before <- workflow_data$integration_steps_before_stale
        status <- workflow_data$tab_status
        steps <- c("integration_model", "integration_results", "integration_enrichment", "integration_record")
        if (stale && is.null(before)) {
            workflow_data$integration_steps_before_stale <- status[intersect(steps, names(status))]
            status[["integration_model"]] <- "pending"
            status[["integration_results"]] <- "pending"
            status[["integration_enrichment"]] <- "disabled"
            status[["integration_record"]] <- "disabled"
            workflow_data$tab_status <- status
        } else if (!stale && !is.null(before)) {
            workflow_data$integration_steps_before_stale <- NULL
            status[names(before)] <- before
            workflow_data$tab_status <- status
        }
        workflow_data$integration_model_stale <- stale
    })
    invisible(NULL)
}

#' The box that says the model shown is of an earlier sample table (UX review G1-23), or NULL.
#' @noRd
integrationStaleModelUi <- function(workflow_data, texts = integrationGuiTexts()) {
    if (!isTRUE(workflow_data$integration_model_stale)) return(NULL)
    shiny::div(class = "alert alert-warning", role = "alert", sprintf(texts[["model_stale"]], texts[["run_button"]]))
}

# ------------------------------------------------------------------------------------------------
# The Model tab (KIT-140).
# ------------------------------------------------------------------------------------------------

#' The parameters the confirmed sample table fixes (KIT-139 shows their effect and confirms it): shown on the Model
#' tab as set, not offered again, so that the model is trained on the table the user confirmed.
#' @noRd
INTEGRATION_GUI_MATCHING_PARAMETERS <- c("technical_replicates", "internal_standards", "missing_samples")

#' Whether a parameter's default still awaits the owner's decision: its `settled_by` says so (KIT-240, VAL-221 (4); no
#' model, Results or Enrichment default today, KIT-267: the others name their decision and ledger row).
#' @param entry One entry of `integrationMofaParameterSpec()` or `integrationResultsParameterSpec()`.
#' @noRd
integrationParameterProvisional <- function(entry) {
    grepl("awaiting the owner", entry$settled_by, fixed = TRUE)
}

#' A setting's label, its choices' labels and its help, from the wording table; a parameter or value without an entry
#' shows its own name.
#' @noRd
integrationParameterText <- function(texts, prefix, name, value = NULL) {
    key <- paste(c(prefix, name, value), collapse = "_")
    if (key %in% names(texts)) texts[[key]] else if (is.null(value)) name else as.character(value)
}

#' A parameter's input type (KIT-152): the spec entry's `type`, else read from the entry as the Model tab always did
#' (`choice` with choices, `flag` with a logical default, `whole` otherwise). The other types: `number` (any number) and
#' `factors` (`all` or factor names, KIT-063's `factors_shown`).
#' @param entry One entry of a parameter spec.
#' @noRd
integrationParameterType <- function(entry) {
    entry$type %||% (if (!is.null(entry$choices)) "choice" else if (is.logical(entry$default)) "flag" else "whole")
}

#' A tab's settings, built from its parameter spec (KIT-140; KIT-152 for any tab and a type per parameter): one input
#' per parameter, its default the spec's, so a default changed in the table changes the screen with no edit here; a
#' choice as buttons, a flag as a tick box, a whole number or a number as a number box, factors as a list to pick from
#' (its choices filled by the tab once a model is shown). Each label carries "decided", or the mark of a default that
#' still awaits the owner's decision (`integrationParameterProvisional`).
#' @param ns The module's namespace function.
#' @param spec `integrationMofaParameterSpec()` or `integrationResultsParameterSpec()`.
#' @param exclude Parameters not offered (the Model tab: those the confirmed sample table fixed).
#' @param testid The prefix of each input's test id.
#' @param note The sentence above the inputs.
#' @return A tag list.
#' @noRd
integrationModelSettingsUi <- function(ns, spec = integrationMofaParameterSpec(), texts = integrationGuiTexts(),
    exclude = INTEGRATION_GUI_MATCHING_PARAMETERS, testid = "integration-model-param-", note = texts[["settings_provisional"]],
    details = list()) {
    inputs <- lapply(setdiff(names(spec), exclude), function(name) {
        entry <- spec[[name]]
        id <- ns(paste0("param_", name))
        mark <- texts[[if (integrationParameterProvisional(entry)) "mark_provisional" else "mark_decided"]]
        label <- shiny::tagList(integrationParameterText(texts, "param", name), " ",
            shiny::tags$small(class = "text-muted", sprintf("(%s)", mark)))
        input <- switch(integrationParameterType(entry),
            choice = shiny::radioButtons(id, label, choiceNames = lapply(entry$choices, function(value)
                integrationParameterText(texts, "choice", name, value)), choiceValues = entry$choices, selected = entry$default),
            flag = shiny::checkboxInput(id, label, value = isTRUE(entry$default)),
            number = shiny::numericInput(id, label, value = entry$default),
            factors = shiny::selectInput(id, label, choices = stats::setNames(entry$default,
                integrationParameterText(texts, "choice", name, entry$default)), selected = entry$default, multiple = TRUE),
            shiny::numericInput(id, label, value = entry$default, step = 1))
        help <- paste0("help_", name)
        shiny::div(`data-testid` = paste0(testid, name), input,
            if (help %in% names(texts)) shiny::helpText(texts[[help]]),
            # T-3: the simulations' full text, closed until asked for.
            if (!is.null(details[[name]])) shiny::tags$details(
                shiny::tags$summary(integrationLayoutTexts()[["model_support_details"]]), shiny::p(details[[name]])))
    })
    shiny::tagList(shiny::p(shiny::em(note)), inputs)
}

#' What a training run does, for the progress line. The engine reports no count of its trainings, so none is shown.
#' @param settings `integrationModelSettings()`'s value.
#' @noRd
integrationModelRunningText <- function(settings) {
    layout <- integrationLayoutTexts()
    seeds <- as.integer(settings$training_seeds %||% 1L)
    paste(c(if (seeds > 1L) sprintf(layout[["model_running_seeds"]], seeds) else layout[["model_running_one"]],
        if (isTRUE(settings$support_check)) layout[["model_running_support"]], layout[["model_running_no_count"]]),
        collapse = " ")
}

#' A model trained in the app's own process leaves the server busy until it ends, so the browser says it: the next line
#' reads that the model is training and later steps that read "Done" read "Out of date", until the app is idle again. A
#' frame the server has drawn anew meanwhile is left as drawn.
#' @param id The Train button's id.
#' @param words The line.
#' @noRd
integrationTrainingScript <- function(id, words, bar_words) {
    sprintf(paste("var id = %s, words = %s, barWords = %s; setTimeout(function() {",
        "var b = document.getElementById(id), page = b && b.closest('.integration-page');",
        "if (!page || page.querySelector('.integration-training-line')) return;",
        "var next = page.querySelector('.omic-next');",
        "var line = document.createElement('div'); line.className = 'omic-next integration-training-line';",
        "line.setAttribute('role', 'status'); var p = document.createElement('p'), strong = document.createElement('strong');",
        "strong.textContent = words; p.appendChild(strong); line.appendChild(p);",
        "if (next) { next.parentNode.insertBefore(line, next); next.style.display = 'none'; }",
        "var bar = b.closest('.omic-bar'), status = bar && bar.querySelector('[id$=bar_status]'), shown = null;",
        "if (status) { shown = document.createElement('span'); shown.className = 'integration-training-status';",
        "var tag = document.createElement('span'), said = document.createElement('span');",
        "tag.className = 'omic-tag omic-tag-running'; tag.textContent = 'Running'; said.textContent = barWords;",
        "shown.appendChild(tag); shown.appendChild(document.createTextNode(' ')); shown.appendChild(said);",
        "status.parentNode.insertBefore(shown, status); status.style.display = 'none'; }",
        "var steps = page.querySelector('.omic-frame[data-steps]'), before = steps && steps.getAttribute('data-steps');",
        "var after = before && JSON.stringify(JSON.parse(before).map(function(s) {",
        "if (['results', 'enrichment', 'record'].indexOf(s.value) > -1 && s.word === 'Done') {",
        "s.word = 'Out of date'; s.state = 'outdated'; } return s; }));",
        "if (after) steps.setAttribute('data-steps', after);",
        "$(document).one('shiny:idle', function() {",
        "if (after && steps.getAttribute('data-steps') === after) steps.setAttribute('data-steps', before);",
        "line.remove(); if (next) next.style.display = '';",
        "if (shown) { shown.remove(); status.style.display = ''; }",
        "}); }, 0);"),
        jsonlite::toJSON(id, auto_unbox = TRUE), jsonlite::toJSON(words, auto_unbox = TRUE),
        jsonlite::toJSON(bar_words, auto_unbox = TRUE))
}

#' The settings the confirmed sample table fixed, in words.
#' @param parameters The confirmed parameters (`workflow_data$integration_alignment$parameters`).
#' @return A character vector.
#' @noRd
integrationModelMatchingSettings <- function(parameters, spec = integrationMofaParameterSpec(), texts = integrationGuiTexts()) {
    names <- intersect(INTEGRATION_GUI_MATCHING_PARAMETERS, names(spec))
    settings <- vapply(names, function(name) sprintf(texts[["setting_fixed"]], integrationParameterText(texts, "param", name),
        integrationParameterText(texts, "choice", name, parameters[[name]])), character(1), USE.NAMES = FALSE)
    # KIT-063 item A: a confirmed table with the user's sample match says so.
    match <- parameters[["sample_match_table", exact = TRUE]]
    if (!is.null(match)) settings <- c(settings, sprintf(texts[["setting_sample_match"]], length(match$run)))
    settings
}

#' A tab's settings as its inputs give them (KIT-140; KIT-152 for any tab), in the spec's forms: a choice as text, a
#' flag as TRUE or FALSE, a whole number as an integer, a number as a double, factors as `all` or the names picked (`all`
#' among them, or none picked, is `all`). The number of most variable features is set only when that selection is
#' chosen. Refused in words (`integration_parameters_invalid`): a number box left empty, or not a whole number where one
#' is needed.
#' @param values The inputs' values, named by parameter.
#' @param spec,exclude As `integrationModelSettingsUi()`.
#' @return The parameters, named.
#' @noRd
integrationModelSettings <- function(values, spec = integrationMofaParameterSpec(), texts = integrationGuiTexts(),
    exclude = INTEGRATION_GUI_MATCHING_PARAMETERS) {
    refuse <- function(name) integrationGuiRefuse(sprintf(texts[["setting_not_whole"]], integrationParameterText(texts, "param", name)),
        "integration_parameters_invalid")
    out <- list()
    for (name in setdiff(names(spec), exclude)) {
        entry <- spec[[name]]
        value <- values[[name]]
        type <- integrationParameterType(entry)
        out[name] <- list(if (type == "choice") {
            if (is.null(value)) entry$default else as.character(value)
        } else if (type == "flag") {
            if (is.null(value)) entry$default else isTRUE(value)
        } else if (type == "factors") {
            if (!length(value) || "all" %in% value) entry$default else as.character(value)
        } else if (is.null(value)) {
            # An input not yet drawn takes the table's default, as the screen shows it.
            entry$default
        } else if (length(value) != 1L || is.na(value)) {
            if (type == "number") NA_real_ else NA_integer_
        } else if (type == "number") {
            if (!is.numeric(value)) integrationGuiRefuse(sprintf(texts[["setting_not_number"]],
                integrationParameterText(texts, "param", name)), "integration_parameters_invalid")
            as.numeric(value)
        } else {
            if (!is.numeric(value) || value != round(value)) refuse(name)
            as.integer(value)
        })
    }
    # KIT-151 (INT-12): the number kept and the observed share are set only when features are selected.
    unused <- character()
    if ("feature_selection" %in% names(out) && identical(out$feature_selection, "none")) {
        unused <- intersect(c("features_per_view", "min_observed_fraction"), names(out))
        out[unused] <- list(features_per_view = NA_integer_, min_observed_fraction = NA_real_)[unused]
    }
    for (name in setdiff(names(out), unused)) {
        if (is.double(out[[name]]) && length(out[[name]]) == 1L && is.na(out[[name]])) {
            integrationGuiRefuse(sprintf(texts[["setting_not_number"]], integrationParameterText(texts, "param", name)),
                "integration_parameters_invalid")
        }
        if (is.integer(out[[name]]) && length(out[[name]]) == 1L && is.na(out[[name]])) refuse(name)
    }
    out
}

#' The model's parameters for a run: the confirmed table's (inputs, data sets and the matching rules) with the tab's
#' method settings.
#' @noRd
integrationModelParameters <- function(confirmed, settings) {
    parameters <- confirmed
    parameters[names(settings)] <- settings
    parameters
}

#' The checks a model run makes before any training (KIT-140; `runIntegrationModel`'s, made in the app's process before
#' a run is handed to the managed worker): the inputs imported and at the head, every input unchanged on disk, the
#' parameters resolved against the inputs, MOFA2 and its Python available. Refused in the model's words and classes.
#' @param manager The integration store.
#' @param parameters The run's parameters.
#' @param probe The capability probe.
#' @return `list(source, parameters, request)`: the inputs state's reference, the resolved parameters (accepted on the
#'   head with the model), and the worker request's parameters: the resolved ones with a sample match kept in the store
#'   and named by its table's reference (KIT-148; `integrationStoreSampleMatch`), so that a match of any size stays
#'   within the request's 64 KiB.
#' @noRd
integrationModelPrecheck <- function(manager, parameters, probe = integrationMofaCapability) {
    withWorkflowStateScope(manager, function() {
        source <- getWorkflowStateReference(manager, INTEGRATION_INPUTS_STATE)
        if (is.null(source) || !identical(manager$current_state, INTEGRATION_INPUTS_STATE)) {
            integrationRefuse("the integration inputs are not imported; import them first", "integration_inputs_missing")
        }
        object <- readWorkflowExecutionComponents(manager, source, fields = "inputs")
        integrationAssertInputsCurrent(object)
        resolved <- integrationResolveMofaParameters(object, parameters)
        capability <- probe()
        if (!isTRUE(capability$available)) {
            integrationRefuse(sprintf("the integration model cannot be trained here: %s", capability$reason),
                "integration_mofa_unavailable")
        }
        request <- resolved
        if (!is.null(resolved$sample_match_table)) {
            request$sample_match_table <- integrationStoreSampleMatch(manager, resolved$sample_match_table)
        }
        list(source = source, parameters = resolved, request = request)
    })
}

#' What the Model tab shows of a trained model (KIT-140; only this, anything richer is KIT-063's): whether training
#' settled (rounds against the maximum), the factors kept against those asked for, the samples, the variance explained
#' per data set as a compact table and the model file's checksum.
#' @param value The model's product (`integrationModelProduct`).
#' @param parameters The run's resolved parameters.
#' @return `list(converged, convergence, factors, samples, variance, saved)`.
#' @noRd
integrationModelSummary <- function(value, parameters, texts = integrationGuiTexts()) {
    iterations <- as.integer(value$elbo$iterations)
    maxiter <- as.integer(parameters$maxiter)
    # KIT-151 (INT-15): how training stopped, as the product keeps it (a product without it: fewer rounds than the limit).
    stopped_by <- value$elbo$stopped_by %||% NA_character_
    converged <- if (!is.na(stopped_by)) identical(stopped_by, "convergence_rule") else isTRUE(iterations < maxiter)
    total <- value$variance_total
    features <- value$view_summary$features_model[match(total$view, value$view_summary$view)]
    variance <- data.frame(total$view, as.integer(features), sprintf("%.2f", total$r2_percent), stringsAsFactors = FALSE)
    names(variance) <- unname(texts[c("col_view", "col_model_features", "col_variance")])
    sha256 <- value$model_file$sha256
    list(converged = converged,
        convergence = if (converged) sprintf(texts[["result_converged"]], iterations, maxiter) else
            sprintf(texts[["result_not_converged"]], maxiter),
        factors = sprintf(texts[["result_factors"]], ncol(value$factors) - 1L, as.integer(parameters$num_factors)),
        samples = sprintf(texts[["result_samples"]], nrow(value$samples), as.integer(value$shared_samples)),
        variance = variance,
        saved = if (is.character(sha256) && length(sha256) == 1L && !is.na(sha256)) sprintf(texts[["result_saved"]], sha256))
}

#' KIT-445 item 6: the time an input was saved, as the user's clock shows it. The manifest keeps UTC (`written_at`,
#' "YYYY-MM-DDTHH:MM:SSZ"); the screen shows the same moment in the computer's time zone with its abbreviation. A time that
#' does not parse keeps the earlier text, minute and "UTC".
#' @param written The manifest's `written_at`.
#' @param texts `integrationGuiTexts()`.
#' @return One string.
#' @noRd
integrationSavedAtText <- function(written, texts = integrationGuiTexts()) {
    moment <- as.POSIXct(written, tz = "UTC", format = "%Y-%m-%dT%H:%M:%SZ")
    if (!is.na(moment)) return(format(moment, "%Y-%m-%d %H:%M %Z", tz = ""))
    sprintf(texts[["saved_at"]], sub("^(\\d{4}-\\d{2}-\\d{2})T(\\d{2}:\\d{2}).*$", "\\1 \\2", written))
}

# ------------------------------------------------------------------------------------------------
# The page layout (UX layout, 28 Dec 2026): each tab's frame, action bar, result card and state, on the shared parts of
# `utils_page_frame.R`. DRAFT WORDING FOR THE OWNER.
# ------------------------------------------------------------------------------------------------

#' The words the layout added.
#' @noRd
integrationLayoutTexts <- function() {
    c(import_working = "Importing the selected data sets.",
        import_da_note = "The column \"Differential analysis\" is needed only for the co- and anti-regulation tab.",
        col_differential = "Differential analysis",
        da_included = "included",
        da_not_run = "not run",
        da_out_of_date = "out of date",
        da_not_included = "not included",
        da_not_used = "not used",
        model_running_one = "Training the model.",
        model_running_seeds = "Training %d models, one for each starting seed.",
        model_running_support = "Then the support check: up to 24 more trainings with part of the study left out.",
        model_running_no_count = "No count is shown while it runs.",
        
        busy = "Another step is running.",
        import_off_omics = "Omics ready to combine: %d. At least 2 are needed.",
        import_head_none = "No result yet",
        import_head_ready = "%d omics are ready to combine",
        import_head_done = "Imported: %d omics, %d data sets, %d biological samples",
        import_head_refused = "Not imported",
        import_bar_ready = "Nothing is imported yet.",
        import_bar_done = "The import is below.",
        model_training_line = "Training the model... Please wait: the result appears on this page.",
        model_bar_training = "Training the model...",
        import_bar_saved_again = "An omic was saved again after this import: import again.",
        import_bar_changed = "The selection differs from the current import.",
        import_changed = paste("You changed the selection. The current import still holds %d data sets. Press '%s' to use",
            "the new selection (this starts a new integration)."),
        bar_refused = "The reason is below.",
        align_head_none = "No result yet",
        align_head = "%d biological samples, %d measured in every data set",
        align_bar_ready = "Not confirmed yet.",
        align_bar_done = "Confirmed.",
        align_bar_mismatch = paste("Some names stand in different rows. Only you know whether they are one sample, so no",
            "button is highlighted."),
        align_correct = "Correct the match (optional)",
        align_rules_summary = "What happens before the model",
        align_key_group = "%s: by group and replicate number (for example %s)",
        align_unpaired = "Samples without a partner in at least one data set",
        align_no_shared = "The names saved by each omic",
        pairing_missing_one = paste("1 of %d biological samples is missing in at least one omic. If an omic numbered its",
            "remaining runs in order after a sample was lost, its later samples are paired with the wrong ones. Check the",
            "run names of that group, row by row."),
        model_help_factors = paste("The most patterns the model looks for. 5 is the standard. With few samples use fewer:",
            "MOFA2 warns when there are too many for the number of samples."),
        model_help_support = paste("Trains the model again with samples left out and marks factors that change. Adds up to",
            "24 trainings."),
        model_support_details = "Details and simulation results",
        # T-3 (DRAFT): what stays in view of the two settings whose help reports simulations; the whole help is under
        # "Details and simulation results".
        model_help_input_matrix = paste("The normalised values keep biological differences between samples of the same",
            "group, which the correction can remove; the corrected values protect comparisons between groups when unwanted",
            "variation is correlated with the groups, and can be chosen only when every data set in the model has them. In",
            "simulations, each choice found a pattern that the other one often lost."),
        model_help_scaling = paste("Each selected feature is scaled to mean 0 and standard deviation 1, after the features",
            "are chosen. In a simulation with 20 samples and many missing values, this found a small shared pattern in 26 rather than 12",
            "of 30 simulated data sets."),
        model_more = "More settings",
        step_ready = "Ready",
        enrich_visible_camera_floor_genes_proteins = paste("In simulations, on factors weaker than the main effect,",
            "terms of the features the model used were called at the 5 % level in up to 12.8 % of cases."),
        enrich_visible_camera_floor_metabolites = paste("In simulations, on factors weaker than the main effect, terms of",
            "the metabolites the model used were called at the 5 % level in up to 6.7 % of cases. No lipid data were",
            "simulated."),
        enrich_visible_permutation_genes_proteins = paste("In simulations, on factors weaker than the main effect,",
            "terms of the features the model used were called at the 5 % level in up to 12.7 % of cases."),
        enrich_visible_permutation_metabolites = paste("In simulations, on factors weaker than the main effect, terms of",
            "the metabolites the model used were called at the 5 % level in up to 8.6 % of cases. No lipid data were",
            "simulated."),
        model_off_running = "The training is running.",
        model_running_step = "the training",
        model_head_none = "No result yet",
        model_head_done = "Model trained: %d factors in %d samples",
        model_bar_ready = "Not trained with these settings yet.",
        model_bar_done = "Trained.",
        model_bar_not_converged = "Training did not settle. See below what to change.",
        model_remedy_software = "install the missing software as described below and press Check again",
        model_remedy_setting = "correct the setting the bar names",
        results_head_none = "No result yet",
        results_head = "%d factors in %d biological samples; the support check marks %d of them as supported",
        results_head_unassessed = "%d factors in %d biological samples; the support check was not run",
        results_head_part = "Showing %d of %d factors (set by 'Factors shown').",
        results_line = "%s (%s): share of its variation between your groups: %s. Share of the variation of each data set: %s.",
        results_line_between = "%s%%, adjusted p = %s",
        results_line_view = "%s %s%%",
        results_table_heading = "All factors in one table",
        results_table_help = paste("Data set columns: percentage of the variation of that data set's selected features.",
            "'Support check' is the check described under Support and seeds."),
        results_col_between = "Between the groups, % (adjusted p)",
        results_col_support = "Support check",
        results_links = "On this page:",
        link_limits = "Limitations",
        results_number_kept = "The results still use %s.",
        link_variance = "Variance",
        link_groups = "Groups",
        link_top = "Top features",
        link_concordance = "Gene by gene",
        link_support = "Support",
        link_correlation = "Factor to factor",
        link_files = "Files",
        results_look_variance = "Look for a factor with a high share in data sets of more than one omic.",
        results_look_groups = "Look for a factor whose groups lie apart.",
        results_look_top = "The features with the largest weights on the chosen factor.",
        results_look_support = "Which factors stay the same when samples are left out.",
        results_look_correlation = "Factors should differ from each other: values near 0.",
        results_files = "Files saved with the results",
        results_bar_ready = "Not saved yet. The report needs the saved results.",
        results_bar_done = "Saved. The files are named below.",
        results_bar_stale = "The sample table was changed after this model was trained.",
        results_saving = "Saving the tables and figures.",
        results_details_table = "Table of these values",
        results_details_groups = "Tables: test results, factor values, factors in pairs",
        results_details_top = "Values against the factor, heat map, table",
        results_details_seeds = "Agreement across the training seeds",
        enrich_step_what = "1. Choose the factor, the data set and the database",
        enrich_step_tables = "2. Download the pathway tables (once per database)",
        enrich_step_run = "3. Run",
        enrich_need_tables = "Download the pathway tables first.",
        enrich_string_no_tables = "STRING needs no pathway tables.",
        enrich_need_run = "Run the enrichment first.",
        enrich_running = "The enrichment or the download is running.",
        enrich_identifiers = "%d of %d values in this column look like %s identifiers.",
        enrich_reliable = "How reliable is each test? (simulation results)",
        enrich_head_none = "No result yet",
        enrich_head_done = "%s in %s: enrichment done",
        enrich_bar_ready = "Not run yet.",
        enrich_bar_done = "The result is below.",
        record_head_none = "No result yet",
        record_head_earlier = "Out of date",
        record_head_failed = "No new report",
        results_summary_scroll = "Factor summary table, scrolls sideways",
        record_head_done = "Report made: %s",
        record_bar_ready = "Not saved yet.",
        record_bar_done = "The record and the report are saved.",
        record_replaced = "The earlier files were replaced.",
        record_what_heading = "What is saved"
    )
}

#' Why no step can start now, or NULL.
#' @noRd
integrationBusyReason <- function(session) workflowDaBusyText(workflowSessionRunningStep(session))

#' A time as the pages write it.
#' @noRd
integrationTimeText <- function(time) format(time, "%d %b %Y, %H:%M")

#' A tab: the settings left, the result card right.
#' @noRd
integrationPageUi <- function(settings, card) {
    shiny::fluidRow(shiny::column(4, shiny::div(class = "integration-settings", settings)), shiny::column(8, card))
}

#' A tab's result card: the headline drawn by the server (`card_head`), then the tab's own outputs.
#' @noRd
integrationCardUi <- function(ns, ...) {
    testid(shiny::div(class = "omic-card", shiny::uiOutput(ns("card_head")), ...), "omic-result-card")
}

#' Hand a tab's state to the shell and draw its bar's word and its card's headline.
#' @param key The tab's status key.
#' @param page `reactive()` of the facts for the next line (`state`, `button`, and as needed `variant` and `{name}`s).
#' @param bar `reactive()` of `omicBarStatusUi()`'s arguments.
#' @param head `reactive()` of the headline, or NULL for a tab without a card.
#' @noRd
integrationRegisterPage <- function(output, workflow_data, key, page, bar, head = NULL) {
    shiny::observe(setOmicPageState(workflow_data, key, page()))
    output$bar_status <- shiny::renderUI(do.call(omicBarStatusUi, bar()))
    if (!is.null(head)) output$card_head <- shiny::renderUI(shiny::tags$h3(head()))
    invisible(NULL)
}

#' Whether the results of the model accepted last are saved (what the record's save itself asks).
#' @noRd
integrationResultsSaved <- function(workflow_data) {
    workflow_data$integration_results
    workflow_data$integration_model
    manager <- workflow_data$state_manager
    !is.null(manager) && !is.null(manager$.context$snapshot$exports[[INTEGRATION_MODEL_OPERATION]]$results)
}

#' The steps whose finished work is of an earlier sample table or model: they read "Out of date".
#' @noRd
integrationOutdatedSteps <- function(workflow_data) {
    status <- workflow_data$tab_status
    complete <- function(key) identical(status[[key]], "complete")
    stale <- isTRUE(workflow_data$integration_model_stale)
    saved <- integrationResultsSaved(workflow_data)
    enriched <- !is.null(workflow_data$integration_enrichment)
    recorded <- !is.null(workflow_data$integration_record)
    training <- isTRUE(workflow_data$integration_training)
    saved_again <- any(workflow_data$integration_scan$omics$status == "changed")
    c(if (complete("integration_import") && saved_again) "integration_import",
        if (complete("integration_model") && (training || isTRUE(workflow_data$integration_model_changed))) "integration_model",
        if (stale && saved || complete("integration_results") && (!saved || training)) "integration_results",
        if (stale && enriched || complete("integration_enrichment") && (!enriched || training)) "integration_enrichment",
        if (stale && recorded || complete("integration_record") && (!recorded || training)) "integration_record")
}

#' What the frame shows: where the user is, the step states and the next line, from the same facts.
#' @noRd
integrationFrameValues <- function(experiment_label, paths, workflow_data, selected, shell) {
    where <- list(omic = shell$label, experiment = experiment_label, folder = paths$results_dir %||% paths$source_dir)
    facts <- list(tab_status = workflow_data$tab_status, outdated = integrationOutdatedSteps(workflow_data),
        table_changed = isTRUE(workflow_data$integration_model_stale))
    values <- vapply(shell$tabs, `[[`, character(1), "value")
    keys <- vapply(shell$tabs, `[[`, character(1), "status_key")
    open <- keys[[max(1L, match(selected %||% values[[1L]], values), na.rm = TRUE)]]
    page <- workflow_data$page_states[[open]]
    states <- tryCatch(omicFactStates("integration", facts), error = function(error) NULL)
    # The Record tab's button saves the results itself: with a trained model its step is not one that cannot be done.
    if (!is.null(states) && !facts$table_changed && !is.null(workflow_data$integration_model) &&
        !isTRUE(workflow_data$integration_training) && is.function(workflow_data$integration_save_results)) {
        states$word[states$key == "integration_record" & states$state == "wait"] <- integrationLayoutTexts()[["step_ready"]]
    }
    next_step <- tryCatch(omicWorkflowNextLine("integration", NULL, open, facts, states, page),
        error = function(error) omicNextLineFailed(conditionMessage(error)))
    # a page that says its own state always has a line
    if (!is.null(page) && !length(next_step$text)) next_step <- omicNextLineFailed("the line is empty")
    list(where = where, next_step = next_step, states = states)
}

#' A column heading that may break after each underscore of a data set's name, and not at the hyphen of "p-value"; the
#' text read or copied is unchanged.
#' @noRd
integrationHeadingBreaks <- function(x) {
  gsub("p-value", "<span style=\"white-space: nowrap;\">p-value</span>",
    gsub("_", "_<wbr>", htmltools::htmlEscape(x), fixed = TRUE), fixed = TRUE)
}

#' The style rules of the integration tabs, and the one script they need: a closed "Details" tells Shiny when it opens,
#' so that what is inside is drawn.
#' @noRd
integrationLayoutHead <- function() {
    htmltools::singleton(shiny::tags$head(
        shiny::tags$style(shiny::HTML("
  .integration-section { scroll-margin-top: 110px; border-top: 1px solid #767e88; padding-top: 8px; margin-top: 16px; }
  .integration-links a { margin-right: 14px; text-decoration: underline; }
  .integration-settings .shiny-options-group > .radio:only-child input[type=radio] { position: absolute; opacity: 0; }
  .integration-settings .shiny-options-group > .radio:only-child label { padding-left: 0; }
  .integration-page details > summary { display: list-item; cursor: pointer; text-decoration: underline; margin: 6px 0; }
  /* one column per data set: a heading breaks between words and after the underscores of a data set's name; only
     below 1200 px, where six data sets do not fit otherwise, may a data set's name also break inside a word */
  @media (max-width: 1199px) {
    [data-testid='integration-results-summary-table'] th:nth-child(n+4),
    [data-testid='integration-results-summary'] th:not(:first-child):not(:nth-last-child(-n+2)) {
      overflow-wrap: anywhere; }
  }
  /* with up to six data sets each of their columns is at least as wide as the word it starts with (nothing is shown) */
  [data-testid='integration-results-summary-table'] tr:not(:has(> th:nth-child(10))) > th:nth-child(n+4)::after {
    content: 'Explained'; display: block; height: 0; visibility: hidden; white-space: nowrap; }
  /* a number stays on one line, a sentence in the second table wraps between words; narrow side padding */
  [data-testid='integration-results-summary-table'] .table.shiny-table > * > tr > *,
  [data-testid='integration-results-summary'] .table > * > tr > * { padding-left: 3px; padding-right: 3px; }
  [data-testid='integration-results-summary-table'] td,
  [data-testid='integration-results-summary'] td:not(:nth-last-child(-n+2)) { white-space: nowrap; }
  .omic-bar:has(.omic-tag-attention) .omic-main .btn.btn { background: transparent; color: inherit !important;
    border-color: #767e88; font-weight: 400; }
  .tab-pane:has(.integration-need-tables) .omic-bar .btn.btn[id$='-download'] { background: #1f6fa8;
    border-color: #1f6fa8; color: #fff !important; font-weight: 700; }
        ")),
        shiny::tags$script(shiny::HTML("
  document.addEventListener('toggle', function(e) {
    if (!window.jQuery || !e.target.closest('.integration-page')) return;
    window.jQuery(e.target).trigger('shown.bs.collapse');
    window.jQuery(window).trigger('resize');
  }, true);
        "))))
}
