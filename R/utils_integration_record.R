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

# KIT-142: the integration analysis record, its replay and its report. The record is the omics' analysis record
# (`buildWorkflowAnalysisRecord`, derived from the integration store's head); for an integration store its model
# analysis carries one more block, `integration`, with what the integration adds: every input (omic, data sets,
# manifest checksum, matrix role, correction), the confirmed sample match (with an uploaded match table), every model
# setting with its status (decided, provisional default, set by the user, from the data), the software versions, the
# model's identity and checksum, the saved results' settings and files, MOFA2's warnings and the claim limit (KIT-060
# D10). Replay re-imports the recorded inputs (each checked by its checksum) into a new store, trains the model with
# the recorded settings and compares it with the recorded model numerically (INT-6). The study parameters, the methods
# paragraph and the report read every value from the record; nothing here is hard-coded. One wording table,
# `integrationRecordTexts()`.

#' Every string of the integration record, its study parameters, methods paragraph, report and Record tab (KIT-142):
#' one table, drafts the user sets the final wording of (docs/qa/workflow-execution/kit/kit-138/wording.md, section
#' KIT-142). `%s`/`%d` are filled in the order the comment beside each entry gives.
#' @return A named character vector.
#' @noRd
integrationRecordTexts <- function() {
    c(
        # Status of a setting in the record (and its legend).
        status_decided = "decided",
        # KIT-240 r1.4 (AUDIT-KIT-240-impl I05): the Enrichment tab's word for a default not yet confirmed.
        status_provisional_default = "default not yet confirmed",
        status_user_set = "set by the user",
        status_input = "from the data",
        # The study parameters' and report's sections.
        report_title = "Multi-omics integration report",
        report_intro = paste("This report was written by MultiScholaR from the integration's analysis record. Every value",
            "below is read from the record."),
        section_methods = "Methods (draft)",
        # Record tab (DRAFT, the owner sets the final wording).
        report_button = "Download the report",
        copy_button = "Copy the methods text",
        copy_done = "The methods text is copied.",
        copy_failed = "The text could not be copied. Select it above and copy it.",
        record_outdated = paste("The analysis changed after the report was written. Press 'Save the results and write the",
            "report' again."),
        methods_draft_note = paste("A draft for the methods section, written from the record: check the wording before",
            "using it."),
        section_inputs = "Data sets combined",
        section_matching = "Sample matching",
        section_samples = "Biological samples in the model",
        # KIT-348 (E2); DRAFT wording for the owner.
        section_run_match = "Run behind each biological sample, per omic",
        run_match_intro = paste("Every run that entered the model and the biological sample it was given. Check that the runs of",
            "each biological sample are the ones you expect in every omic."),
        col_run = "Run",
        col_biological_sample = "Biological sample",
        section_settings = "Settings",
        section_model = "The trained model",
        section_variance = "Variance explained in each data set's selected features (all factors together)",
        section_results = "Saved results",
        section_notes = "Notes from the model",
        # KIT-239 (INT-28): the report's section after the Methods draft (its sentences: `integrationGuiTexts()`).
        section_limitations = "Limitations",
        section_legend = "What the status of a setting means",
        none_recorded = "None recorded.",
        # Table headers.
        col_omic = "Omic",
        col_datasets_in_model = "Data sets in the model",
        col_values = "Values",
        col_correction = "Correction for unwanted variation (RUV)",
        col_group_corrected = "Corrected with the groups as replicate sets",
        col_checksum = "Checksum of the saved data (SHA-256)",
        col_field = "Item",
        col_value = "Value",
        col_setting = "Setting",
        col_name = "Internal name",
        col_status = "Status",
        col_settled_by = "Basis for the default",
        col_applies_to = "Applies to",
        col_file = "File",
        col_view = "Data set",
        col_variance = "Variance explained in the selected features (%)",
        col_note = "Note",
        col_status_meaning = "Meaning",
        # KIT-445 item 2 (DRAFT): no ledger vocabulary in the legend.
        legend_decided = "a standard setting of the app",
        # KIT-240 (VAL-221 (4)): printed in every report; only a default that still waits carries this status.
        legend_provisional_default = "a default not yet confirmed",
        legend_user_set = "changed by the user from the default",
        legend_input = "taken from the imported data",
        applies_model = "model",
        applies_results = "results",
        yes = "yes",
        no = "no",
        not_recorded = "not recorded",
        values_corrected = "corrected for unwanted variation",
        values_normalised = "normalised, not corrected",
        # KIT-153: the omic saved corrected values too; the model used the normalised ones.
        values_uncorrected_available = "normalised, not corrected (the omic's corrected values were not used)",
        # The sample-matching facts.
        match_rule = "How samples were matched",
        match_rule_saved = "by the biological-sample column each omic saved",
        # %d: runs.
        match_rule_user = "by the biological-sample column each omic saved, corrected by an uploaded table (%d runs moved)",
        match_table_checksum = "Checksum of the uploaded match (SHA-256)",
        match_samples = "Biological samples in the model",
        match_shared = "Measured in every data set",
        match_confirmed_at = "Sample table confirmed at",
        match_design_file = "Sample table saved as",
        match_design_checksum = "Checksum of the saved sample table (SHA-256)",
        match_file = "Uploaded match saved as",
        # The model facts.
        model_mofa2 = "MOFA2",
        model_mofapy2 = "mofapy2",
        model_python = "Python",
        model_r = "R",
        model_reticulate = "reticulate",
        model_precision = "Numeric precision",
        model_iterations = "Training rounds",
        model_settled = "Training settled (stopped by its convergence rule, not at the limit)",
        model_factors = "Factors (kept, asked for)",
        model_checksum = "Checksum of the model file (SHA-256)",
        model_bytes = "Size of the model file (bytes)",
        model_entity = "Model's identifier in the project",
        model_identity = "Checksum of the model's identity (data and settings)",
        # KIT-151 (INT-14).
        model_seeds = "Models trained (one per seed)",
        # %d: models; %s: the seeds.
        model_seeds_value = "%d (seeds %s)",
        # %d: kept, asked for.
        model_factors_value = "%d of %d",
        # The few-samples note (D7). %d: samples in every data set, the threshold.
        note_few_samples = "Only %d biological samples are measured in every data set (fewer than %d).",
        # DRAFT WORDING FOR THE OWNER (VAL-1214). %d: factors, biological samples, the most factors MOFA2 advises.
        note_factors_many = paste("The model was trained with %d factors on %d biological samples; MOFA2 warns when there are fewer",
            "than four samples per factor and advises no more than about %d."),
        # The methods paragraph (KIT-142), each sentence from the record's values.
        # %d: data sets, omics; %s: the list of data sets.
        model_table_changed_field = "Sample table changed after training",
        methods_table_changed = paste("The sample table was changed after this model was trained: the model and everything",
            "reported from it here are for the earlier table."),
        methods_inputs = "%d data sets from %d omics were combined: %s.",
        # %s: the omic, its data sets, its values in words.
        methods_input_item = "%s (%s; %s)",
        # %s: the approach in words.
        methods_input_corrected = "corrected for unwanted variation, %s",
        methods_input_normalised = "normalised, not corrected for unwanted variation",
        # KIT-153. %s: the omic's correction in words (not used).
        methods_input_uncorrected_available = paste("normalised, before correction for unwanted variation; the omic's",
            "corrected values (%s) were not used"),
        # %s: MOFA2, mofapy2, Python, R versions, the precision.
        methods_software = paste("Shared factors were learned with multi-omics factor analysis, MOFA2 %s (mofapy2 %s,",
            "Python %s, R %s), in %s precision."),
        methods_matching_saved = "Samples were matched across omics by the biological-sample column each omic saved.",
        # %d: runs; %s: the checksum.
        methods_matching_user = paste("Samples were matched across omics by the biological-sample column each omic saved,",
            "corrected by a user-supplied match table that assigned %d runs to another biological sample (SHA-256 %s)."),
        methods_replicates_average = "Runs of the same biological sample were averaged (the mean of the observed values).",
        # %d: internal standards removed.
        methods_standards_drop = "Internal standards were removed (%d features).",
        methods_standards_keep = "Internal standards were kept.",
        methods_missing_keep_missing = "Biological samples missing from a data set were kept, with that data set's values missing.",
        methods_missing_drop_incomplete = "Only the biological samples measured in every data set were kept.",
        methods_sparse = "Features measured in fewer than two biological samples were left out.",
        # KIT-151 (INT-12). %d: the fewest samples, the samples; %s: the share.
        methods_sparse_selected = "Features measured in fewer than %d of the %d biological samples (a share of %s) were left out.",
        methods_selection_none = "All remaining features were used",
        # %d: features per data set, twice.
        methods_selection_top_variance = paste("In each data set with more than %d features, the %d with the largest",
            "variance were used (a smaller data set kept all its features)"),
        # KIT-151 (INT-12). %d: features per data set, twice.
        methods_selection_variance_above_trend = paste("In each data set with more than %d features, the %d whose",
            "variance lies furthest above the data set's trend of variance with mean abundance (a lowess fit of each",
            "feature's variance on its mean, span 0.3) were used, a feature selection that also makes the data sets more",
            "equal in size (a smaller data set kept all its features)"),
        methods_scaling_none = "without per-feature scaling.",
        # KIT-151 (INT-24); KIT-246 (INT-31): the evidence's numbers (KIT-151 d, z-rows.tsv), in the Model tab's help's
        # own passage (`integrationScalingEvidenceText`; the owner's words, VAL-251, VAL-293).
        methods_scaling_feature_zscore = paste("each scaled to mean 0 and standard deviation 1 after the selection (which",
            "used the unscaled values).", integrationScalingEvidenceText()),
        # %d: factors asked for; %s: convergence mode; %d: maximum rounds, seed; %s: views scaled, features centred.
        methods_model = paste("The model was asked for %d factors (convergence mode %s, at most %d training rounds, seed",
            "%d; each data set divided by its overall standard deviation: %s; features centred: %s). Variance explained",
            "refers to the selected features of each data set, not to every feature measured."),
        # KIT-348 (E8); DRAFT wording for the owner.
        methods_scale_views_no_effect = paste("Because each feature was scaled to mean 0 and standard deviation 1,",
            "every data set's overall standard deviation was already close to 1, so dividing each data set by it made almost",
            "no difference."),
        # %d: rounds, factors kept, samples, samples in every data set.
        methods_trained_settled = paste("Training settled after %d rounds, stopped by its convergence rule, and kept %d",
            "factors; %d biological samples entered the model, %d of them measured in every data set."),
        # %d: maximum rounds, factors kept, samples, samples in every data set.
        methods_trained_not_settled = paste("Training did not settle: it stopped at the limit of %d rounds before its",
            "convergence rule was met, and kept %d factors; %d biological samples entered the model, %d of them measured in",
            "every data set."),
        # KIT-151 (INT-14). %d: models, first seed, last seed, the reported model's seed; %s: each factor's lowest agreement.
        methods_seeds = paste("The model was trained %d times, from seeds %d to %d (the declared seed and the next whole",
            "numbers), and the model reported is that of seed %d. Each factor's agreement across seeds is the absolute",
            "correlation of its values with the most similar factor of each other model (factors paired one to one, the",
            "most similar pair first); the lowest agreement per factor was %s."),
        # %d: the seed.
        methods_seeds_single = "The model was trained once, from seed %d; the factors' agreement across seeds was not measured.",
        # KIT-240 (VAL-221 (1)). %d: the rank, the models; %s: the distance below the highest final ELBO, the range of the
        # final ELBOs (both in ELBO units).
        # r1.4 (AUDIT-KIT-240-impl I09, I10): the ELBO defined, its units named; the limitation a sentence of its own.
        methods_seeds_elbo = paste("By its final evidence lower bound (ELBO, MOFA2's training objective; higher is better),",
            "the reported model ranked %d of the %d models, %s below the highest (range over the models %s, in the",
            "objective's units)."),
        # r1.5 (owner's decision VAL-252): the rank's basis, from KIT-062's diagnosis and KIT-151c's per-seed rows.
        methods_seeds_elbo_slack = paste("Small differences in the final ELBO can come from where training stopped rather",
            "than from a better solution: one model trained twice in single precision (not the shipped setting) on two",
            "processor models, its matched factors correlated 0.999998, ended 0.676 apart when one run stopped five rounds",
            "later, and in a simulation with 20 samples and slow training five seeds' final values spanned 0.015, with the",
            "declared seed ranked 5 of 5."),
        methods_seeds_limit = paste("The agreement figures describe only the reported model's factors: a factor that other",
            "seeds find but the reported model lacks is not listed."),
        # KIT-151 (INT-17). %s: the variables set.
        methods_pin_applied = paste("Training ran with the maths library on one thread and one fixed code path (%s), under",
            "which models were bit-identical across the processor models tested (three AMD models; an Intel processor not",
            "yet tested); the same data, settings and seed give the identical model on the same software."),
        # %s: the reason.
        methods_pin_not_applied = paste("The maths library could not be fixed to one thread and one code path for this",
            "training (%s); the model is identical on the same computer and software, agrees to about 1e-12 on other",
            "processors, and a factor near the detection limit can differ between processor models."),
        # KIT-349 (VAL-864; DRAFT).
        replay_support_check_not_recorded = paste("This record was saved before the check of which factors the data support",
            "existed. The repeat does not run it, as the recorded model did not, so the support of its factors is not assessed."),
        # KIT-349 (VAL-853; DRAFT).
        replay_min_expression_new_default = paste("This record was saved before transcriptomics genes with very few reads were",
            "left out before the features were selected. The repeat applies that rule, so its model can differ from",
            "the recorded one."),
        # KIT-349 (VAL-853; DRAFT). %s: the log2 counts per million; %d: the samples; %s: the genes removed, data set by data set.
        methods_min_expression = paste("Before the features were selected, transcriptomics genes were kept only when their log2",
            "counts per million reached %s in at least %d samples (set from the size of the smallest group, as edgeR's filterByExpr does); genes removed: %s.",
            "The cut-off was calibrated on bacterial RNA data and is used for every organism."),
        # KIT-349 (VAL-855; DRAFT). %s: what was removed.
        methods_remove_before_training = paste("Before the features were selected and the model was trained, %s was removed from",
            "every feature (residuals of a per-feature fit), so the factors describe what is shared inside the groups."),
        methods_remove_group_means = "the average of each group",
        methods_remove_group_means_and_batch = "the average of each group and the declared batch",
        # KIT-349 (VAL-850, VAL-851, VAL-860 to VAL-862; DRAFT). %d: refits; %s: what was left out; %s, %s: the cut-offs.
        methods_support = paste("To see which factors the data support, the model was trained again %d times, each time leaving",
            "out %s, and each factor was matched to its closest factor by its feature weights; a factor was called supported when",
            "the median of its correlations was at least %s, the lowest was at least %s and it was not flagged as resting on one",
            "sample. A factor was flagged when one sample carries more of the factor than 99%% of factors do in normally",
            "distributed data of the same size. This does not show that a factor is a real biological pattern."),
        methods_support_off = "Which factors the data support was not assessed (turned off by the user).",
        methods_support_sample = "one sample",
        methods_support_batch = "one batch",
        methods_support_fold_sample = "one of %d groups of samples",
        methods_support_fold_batch = "one of %d groups of batches",
        # %s: the adjustment's name.
        methods_association = paste("Each factor was related to the experimental groups after training: a one-way analysis",
            "of variance of the factor's values on the group, with the share of the factor's variance that lies between",
            "the groups (R-squared) as the effect size, and p-values adjusted across all the factors of the model (%s)."),
        # VAL-1206 APP-02 (DRAFT WORDING (VAL-1206); the owner sets the final wording). The association with the declared batch
        # (the pairing test). %d: arrangements compared; %s: the smallest possible p-value; %d: factors it was adjusted over;
        # %s: the adjustment's name.
        methods_pairing = paste("Where the samples were declared in pairs (a batch column), each factor was also related to the",
            "declared batch after training: the share of the factor's variation that lies between the batches, with a p-value from",
            "comparing it with the same share for every way of re-pairing the samples inside each group (a sample always stays in its",
            "own group). All %s arrangements were compared, none sampled, so a p-value is never smaller than %s; p-values were",
            "adjusted across the %s tested (%s)."),
        # DRAFT WORDING (VAL-1206; IR-03): the within-groups share, its adjustment and the naming rule. %s: the factor named (or "none").
        methods_pairing_shares = paste("Beside the p-value, the share of the variation left after the differences between groups that",
            "lies between the batches was given, and that share adjusted for the numbers of samples, batches and groups (on the",
            "(batches - 1) x (groups - 1) degrees of freedom). The factor with the smallest adjusted p-value is named as the pairing",
            "factor only if that value is 0.05 or less (a tie goes to the larger within-groups share); factor named: %s."),
        pairing_setting_test = "Association with the declared batch: test",
        pairing_setting_test_value = "exact re-pairing within each group",
        pairing_setting_arrangements = "Association with the declared batch: arrangements compared",
        pairing_setting_floor = "Association with the declared batch: smallest possible p-value",
        pairing_setting_adjust = "Association with the declared batch: p-value adjustment",
        pairing_setting_settled_by = "the declared batch and the design",
        # KIT-349 (VAL-852; DRAFT). %s: the adjustment's name.
        methods_association_permutation = paste("Each factor was related to the experimental groups after training: the share",
            "of the factor's variance that lies between the groups (R-squared), with a p-value from the same share for every",
            "other way of giving the samples to groups of the same sizes (or, where there are more than 100,000 such ways,",
            "10,000 random ways), so that a p-value is never smaller than the design allows; p-values were adjusted across all",
            "the factors of the model (%s)."),
        # KIT-151 (plan item E). KIT-348 (DRAFT, VAL-910/VAL-911). %s: the adjustment's name.
        methods_association_kruskal_wallis = paste("Each factor was related to the experimental groups after training: a",
            "Kruskal-Wallis rank test of the factor's values across the groups, with the share of the factor's variance that",
            "lies between the groups (R-squared of the values, also given adjusted for the numbers of samples and groups) as the",
            "effect size, the test's own rank-based share (H divided by the number of samples minus one) beside it, and",
            "p-values adjusted across all the factors of the model (%s)."),
        # %s: the data sets.
        methods_claim_limit = paste("In %s, unwanted variation had been removed with the groups as replicate sets, which",
            "keeps the differences between groups by construction; p-values for the association of the factors with the",
            "groups are therefore not reported, and the factors are described, not tested."),
        methods_claim_none = paste("The factors were learned without the groups; their association with the groups",
            "describes the model."),
        # KIT-153: the model used the normalised values before correction for unwanted variation.
        methods_claim_uncorrected = paste("The data sets entered the model as their normalised values before correction for",
            "unwanted variation (RUV), so unwanted variation that is correlated with the groups was not removed and can",
            "contribute to a factor's association with the groups."),
        # %s: the settings.
        methods_provisional = "Settings that were provisional defaults at the time of the analysis: %s.",
        # %s: the settings.
        methods_user_set = "Settings changed from their defaults: %s.",
        # KIT-152: the further figures, in the methods paragraph (audits SCI-15 to SCI-17). %d: the features listed.
        methods_top_features = paste("Within each factor and data set, features were ranked by the absolute value of their",
            "weight and the %d highest were listed; since the sign of a factor is arbitrary, a feature's direction has",
            "meaning only against the other features of the same factor. These lists are exploratory: their order was not",
            "tested for stability."),
        # %s: the scale of each data set's values.
        methods_feature_values = paste("Scatter plots show these features' values as given to the model (the runs of a",
            "biological sample averaged, after feature selection and any per-feature scaling, before MOFA2 centres and",
            "scales each data set; %s) against the factor's values, with missing values left out; the features were chosen",
            "from the same model."),
        methods_heatmap_centre = paste("Heatmaps show the same values with each feature centred on its mean, for display",
            "only, the samples in order of the factor's values."),
        methods_heatmap_centre_scale = paste("Heatmaps show the same values with each feature centred on its mean and scaled",
            "to standard deviation 1, for display only, the samples in order of the factor's values."),
        # %d: factors; %s: uwot's version; %d: neighbours; %s: minimum distance; %d: training rounds; %s: the start;
        # %d: seed.
        methods_umap = paste("A UMAP map of the %d factors was drawn with uwot %s (%d neighbours, minimum distance %s, %d",
            "training rounds, %s start, one thread, seed %d)."),
        # %d: factors; %s: Rtsne's version, the perplexity; %d: iterations, seed.
        methods_tsne = paste("A t-SNE map of the %d factors was drawn with Rtsne %s (perplexity %s, exact computation with",
            "theta 0, %d iterations, started from the first two principal components scaled to standard deviation 0.0001,",
            "one thread, seed %d)."),
        # %d: biological samples.
        methods_maps_caution = paste("These maps are pictures of the factors at %d biological samples and are unstable at",
            "this number: the distances and cluster sizes on them are not interpretable, they are not evidence of groups,",
            "and they are reproduced exactly only on the same computer."),
        # KIT-152 correction: what each map drawn depends on.
        methods_maps_umap = "The UMAP map changes with the random seed and the number of neighbours.",
        methods_maps_tsne = paste("The t-SNE map, started from the principal components, does not depend on the random seed",
            "but changes with the perplexity."),
        # %s: the data sets.
        methods_maps_group_corrected = paste("In %s, unwanted variation had been removed with the groups as replicate sets,",
            "so groups separate on these maps by construction."),
        # KIT-152: the further figures in the record's tables, study parameters and report.
        section_outputs = "Further figures",
        col_output = "Figure",
        col_shows = "What it shows",
        col_settings = "Settings",
        out_pairs = "Factors against each other",
        out_pairs_shows = "the factor values of each biological sample, two factors per panel, coloured by group",
        out_top = "Features with the largest weights",
        # %d: the features listed.
        out_top_shows = paste("the %d features per factor and data set with the largest weight in absolute value; a",
            "factor's sign is arbitrary; exploratory, not tested for stability"),
        out_scatter = "Top features against the factor",
        # %s: the scale of each data set's values.
        out_scatter_shows = "the values given to the model (%s) against the factor's values; missing values left out",
        out_heatmap = "Heatmap of the top features",
        out_heatmap_shows_centre = "the same values, each feature centred on its mean, for display only; samples in order of the factor",
        out_heatmap_shows_centre_scale = paste("the same values, each feature centred on its mean and scaled to standard",
            "deviation 1, for display only; samples in order of the factor"),
        out_map_umap = "UMAP map of the factors",
        out_map_tsne = "t-SNE map of the factors",
        # %d: factors, biological samples.
        out_map_shows = "the %d factors of %d biological samples in two dimensions; a picture, not evidence of groups",
        # %s: version; %d: neighbours; %s: minimum distance; %d: training rounds; %s: the start; %d: seed.
        out_umap_settings = "uwot %s; %d neighbours; minimum distance %s; %d training rounds; %s start; one thread; seed %d",
        # %s: version, perplexity; %d: iterations, seed.
        out_tsne_settings = paste("Rtsne %s; perplexity %s; exact (theta 0); %d iterations; started from the first two",
            "principal components; one thread; seed %d"),
        out_caution = "Caution about the maps",
        # %s: the data set, then its scale in words.
        scale_item = "%s: %s",
        scale_log2 = "log2",
        scale_log2_cpm = "log2 counts per million",
        scale_feature_zscore = "scaled per feature",
        scale_unknown = "the scale the omic saved",
        # The Record tab (its title and step are `integrationGuiTexts()`'s `tab_record`, `step_record`).
        record_heading = "Record and report",
        record_intro = paste("Saves the result tables and figures as the Results tab shows them, then writes the analysis",
            "record (what was combined, how samples were matched, every setting, the software versions and the model's",
            "checksum), its study parameters and a report with a draft methods paragraph."),
        record_not_ready = "Train a model at the Model tab first.",
        record_button = "Save the results and write the report",
        # %s: the reason. Which of the button's two parts failed.
        record_results_failed = "The results could not be saved, so no report was written. %s",
        record_report_failed = "The results are saved. The report could not be written. %s",
        # %s: when the report was saved.
        record_kept = "The report saved on %s is still in the folder and has not changed.",
        # %s: the file's name.
        record_old_file = "An earlier report is still in the folder (%s). It was not written from the results just saved.",
        # UX review G1-25. %s: the Results tab's save button, then this tab's.
        record_unsaved = paste("The results of this model are not saved yet. The report would leave them out. Press '%s' on the",
            "Results tab, then '%s' here."),
        # %s: the time of the save for an earlier model; %s: this tab's button.
        record_earlier = "The record and the report saved on %s were made before the latest training.",
        record_earlier_save = "Press '%s' to make them for the present model.",
        record_working = "Writing the record and the report.",
        # %s: the time; %d: files; %s: the folder.
        record_done = "Saved at %s: %d files in %s.",
        # %s: the reason.
        record_refused = "The record was not saved. %s",
        record_methods_heading = "Methods paragraph (draft, from the record)",
        full_details = "Full technical details",
        copy_full_button = "Copy the full text",
        # The short methods text (DRAFT).
        methods_untested_groups_used = paste("The factors were not tested against the experimental groups, because the",
            "groups had been used to remove unwanted variation."),
        methods_untested_too_few = paste("The factors were not tested against the experimental groups: the test needs at",
            "least two groups and enough samples."),
        methods_untested = "The factors were not tested against the experimental groups.",
        methods_untested_share = paste("The tables give, for each factor, the share of its variance that lies between the",
            "groups (R-squared): a description, not a test."),
        short_input_many = "%s (%d data sets)",
        # %s: the omics.
        short_values_normalised = "Normalised, not corrected for unwanted variation: %s.",
        short_values_uncorrected = "Normalised values before correction for unwanted variation: %s.",
        short_values_corrected = "Corrected for unwanted variation: %s.",
        short_claim_limit = paste("In %s, unwanted variation had been removed using the groups, so the factors were not",
            "tested against the groups."),
        short_uncorrected = "Unwanted variation that follows the groups was not removed.",
        short_software = "Shared factors were learned with multi-omics factor analysis (MOFA2 %s, R %s).",
        short_matching_saved = "Samples were matched across omics by biological sample.",
        short_matching_user = "Samples were matched across omics by a supplied table.",
        short_selection_top_variance = "Up to %d features per data set, those with the largest variance, were used.",
        short_selection_variance_above_trend = "Up to %d features per data set were used: those most variable for their abundance.",
        short_replicates_average = "Replicate runs of a sample were averaged.",
        short_selection_none = "All features measured in enough samples were used.",
        short_scaled = "Each feature was scaled to mean 0 and standard deviation 1.",
        short_unscaled = "Features were not scaled one by one.",
        short_model = "The model was asked for %d factors (seed %d).",
        short_settled = paste("Training settled after %d rounds and kept %d factors; %d biological samples entered the model,",
            "%d of them measured in every data set."),
        short_not_settled = paste("Training did not settle within %d rounds and kept %d factors; %d biological samples entered",
            "the model, %d of them measured in every data set."),
        short_seeds = "It was trained from %d seeds; the first is reported.",
        short_support = paste("Support check: the model was trained again %d times, leaving out %s each time; a factor is",
            "supported when its median and lowest correlations with these reach %s and %s and it does not rest on one sample."),
        short_association = paste("Each factor was related to the groups by %s, with p-values adjusted across the factors",
            "(%s)."),
        short_test_permutation = "the share of its variance between groups, with a permutation p-value",
        short_test_anova = "a one-way analysis of variance",
        short_test_kruskal = "a Kruskal-Wallis rank test",
        short_pairing = "Factors were also related to the declared batch by re-pairing samples within each group.",
        short_enrichment = "Factors were also tested for enriched pathways.",
        short_rest = "Settings, versions and limits are in the saved report.",
        record_no_model = "There is no trained model to record. Train a model at the Model tab first.",
        # Replay refusals and warnings, in plain words.
        replay_no_model = "This record holds no integration model, so there is nothing to repeat.",
        # %s: the omic, then the file.
        replay_input_missing = paste("The saved data of %s is no longer at %s, so the analysis cannot be repeated. Give",
            "its new location, or save it again at that omic's Summary tab."),
        # %s: the omic.
        replay_input_changed = paste("The saved data of %s has changed since this analysis was recorded (its checksum",
            "differs), so the analysis cannot be repeated on it."),
        replay_mofa_unavailable = paste("The analysis cannot be repeated on this computer: the MOFA2 software, or the",
            "Python it uses, is not installed."),
        # %s: the differences.
        replay_versions_differ = paste("The analysis was recorded with other software versions (%s); it is repeated and",
            "compared with the recorded model numerically."),
        # %s: the software, recorded, here.
        replay_version_item = "%s %s, here %s",
        # KIT-141: the enrichment of the factors, in the record's tables, study parameters, report and methods paragraph.
        section_enrichment = "Enrichment of the factors",
        section_enrichment_terms = "Enriched terms and pathways",
        # The enrichment sheets' first header. Without it the header was NA, and one NA string empties the workbook's
        # whole shared-string table as openxlsx writes it (run-tests 44799395381).
        col_factor = "Factor",
        col_enrich_database = "Database",
        col_enrich_release = "Release",
        col_enrich_ranking = "How features were ranked",
        col_enrich_direction = "Direction of the factor",
        col_enrich_features = "Features (measured, ranked, in the right form, then found in the database)",
        col_enrich_tests = "Terms or pathways in the table",
        col_enrich_family = "Corrected together for multiple testing",
        col_enrich_term = "Term or pathway",
        col_enrich_description = "Description",
        col_enrich_category = "Category",
        col_enrich_score = paste("Enrichment score (NES), or effect: the difference in mean z-score (correlation-adjusted",
            "tests) or in mean Fisher-transformed correlation (permutation) between the term and the other features"),
        col_enrich_fdr = "False discovery rate (adjusted p-value)",
        # %s: STRING's version, its address.
        enrich_string_release = "STRING %s (%s)",
        # KIT-357 I04 (DRAFT, owner sets the final wording). %d: terms returned; %s: terms per category; %s: bytes.
        col_enrich_kept = "What the record lists of the terms",
        enrich_string_kept = paste("STRING returned %d terms (%s). The record lists them without their member genes;",
            "publications are counted, not listed. The complete answer (about %s bytes), with the member lists and the",
            "publication terms, is kept in the project's saved data under the checksum above."),
        # %s: the correlation; %d: the smallest number of samples.
        enrich_ranking_value = "%s correlation with the factor, a feature needing values in at least %d biological samples",
        # %s: the feature, its data set; %d: +1 or -1.
        enrich_direction_value = "oriented so that the largest weight (%s in %s) is positive (factor multiplied by %d)",
        # %d: measured, ranked, identifiers in the right form.
        # KIT-429 (DRAFT, WORDING-093): "in the right form" is the shape of an identifier; "found" is a confirmed entry
        # (the pathway table for KEGG and Reactome, STRING's name look-up for STRING).
        enrich_counts_value = "%d measured, %d ranked, %d with an identifier in the right form",
        # %d: found in the pathway table.
        enrich_counts_in_table = ", %d found in the pathway table",
        enrich_counts_in_table_not_recorded = ", found in the pathway table: not recorded",
        # %d: with an entry in STRING's name look-up, with none.
        enrich_counts_lookup = ", STRING's name look-up has an entry for %d and none for %d",
        enrich_counts_lookup_unavailable = ", STRING's name look-up could not be reached",
        enrich_counts_lookup_not_recorded = ", STRING's name look-up: not recorded",
        # KIT-433 (DRAFT): the reference organism route. %s: the reference; %d: resolved to one STRING identifier, of the
        # ranked features, ambiguous, without a match, set aside as a second feature on one identifier.
        enrich_counts_reference = paste("; reference organism mapping to %s: %d of %d resolved to one STRING identifier,",
            "%d ambiguous, %s, %d set aside as a second feature on one identifier"),
        # DRAFT WORDING (VAL-1206): the "without a match" count and its two causes. %d: without a match; %d: with no partner
        # in the reference; %d: with a partner without a STRING identifier.
        enrich_counts_no_match = "%d without a match",
        enrich_counts_no_match_split = "%d without a match (%d with no partner in the reference, %d with a partner without a STRING identifier)",
        methods_enrich_no_match = "%d had no match",
        methods_enrich_no_match_split = paste("%d had no match (%d with no partner in the reference organism, %d with a partner",
            "that has no STRING identifier)"),
        enrich_counts_reference_floor = paste("; fewer than %.0f%% of the features could be matched, so the enrichment",
            "describes only part of the data"),
        # %d: with an entry, sent, with none.
        methods_enrich_string_lookup = "STRING's name look-up has an entry for %d of the %d identifiers sent and none for %d.",
        # %d: sent.
        methods_enrich_string_lookup_unavailable = paste("STRING's name look-up could not be reached, so it is not known",
            "how many of the %d identifiers sent STRING has an entry for."),
        methods_enrich_string_lookup_not_recorded = paste("Not recorded: how many of the identifiers STRING has an entry",
            "for, because this STRING answer was saved before the look-up was added."),
        # KIT-433 (DRAFT): the Methods sentence of the reference organism route. %s: the reference, its UniProt proteome id,
        # release, the coverage, the e-value, the identity floor (a phrase), the STRING species; %d: resolved, ranked
        # features, (%.0f %%) the share, ambiguous, without a match, set aside; %s: the reference mapping's identity
        # checksum (its settings), the checksum of the identifier columns read, the cross-reference table's checksum.
        methods_enrich_reference = paste("The identifiers sent to STRING were those of the reference organism mapping",
            "(reciprocal best hits of DIAMOND v2.2.8 searches of the strain's proteins against %s, UniProt proteome %s,",
            "release %s, at least %s %% of both sequences covered, e-value at most %s, %s), STRING species %s: %d of %d",
            "features (%.0f %%) resolved to one STRING identifier, %d were ambiguous and left out, %s and",
            "%d were set aside as a second feature on one identifier (of several features on one identifier the one with",
            "the highest mean over the biological samples was kept). The mapping has not been validated; proteins without",
            "a one-to-one partner leave the list and the background, and a gene with no counterpart in the reference can",
            "pair with a paralogue and take its terms. Checksums: the reference mapping's settings %s, the identifier columns read %s,",
            "cross-reference table %s."),
        methods_enrich_reference_not_recorded = "not recorded",
        methods_enrich_reference_floor = paste("Fewer than %.0f %% of the features could be matched, so the enrichment",
            "describes only part of the data."),
        # KIT-429 (DRAFT): the Methods clause for STRING's own limits (no count in it).
        methods_enrich_limits_string = paste("STRING tests each gene as if it were independent of the others, so genes that",
            "vary together make its p-values too small, and when a large share of the data set follows the factor it",
            "returns very many terms; the factor was learned from these same data, so STRING's results are exploratory,",
            "and this app has not measured STRING's error rate."),
        # %s: the correlation (pearson or spearman); %d: the smallest number of samples.
        methods_enrich_ranking = paste("For enrichment, every measured feature of a data set (not only those given to the",
            "model) was ranked by the %s correlation of its values, the runs of each biological sample averaged, with the",
            "factor's values over the biological samples where both were observed; a feature needed values in at least %d",
            "biological samples. Since the sign of a factor is arbitrary, each factor was first oriented so that its largest",
            "weight over all data sets was positive."),
        # %s: factor, data set; %d: identifiers; %s: STRING's version, the species, the date.
        methods_enrich_string = paste("%s in %s: the complete ranked list (%d identifiers) was submitted to STRING's",
            "ranked enrichment (values/ranks), STRING %s, species %s, on %s."),
        # %s: factor, data set, database; %d: compounds; %s: release, organism; %d: smallest, largest pathway size,
        # pathways tested, seed.
        methods_enrich_pathway = paste("%s in %s: %s pathways were tested by ranked gene-set enrichment (clusterProfiler",
            "GSEA) on %d compounds matched by the chosen identifier column (several features on one compound: the one",
            "with the largest absolute correlation kept), %s, organism %s, pathways with %d to %d measured compounds",
            "(%d pathways), every pathway kept, no random tie-breaking, seed %d."),
        methods_enrich_family = paste("P-values were adjusted with the Benjamini-Hochberg method within one factor, one",
            "data set and one database (STRING: within each of its term categories); they were not adjusted across",
            "factors, data sets or databases. The results depend on external databases at the release stated."),
        # KIT-183 (VAL-51, VAL-53; proposed wording, VAL-41). The numbers in brackets are the simulation's measured rates
        # (docs/qa/workflow-execution/kit/kit-183/results.md), written in as constants.
        col_enrich_strength = "Strength of the factor in this data set",
        enrich_factor_strength = integrationGuiTexts()[["enrich_factor_strength"]],
        enrich_string_test_note = "STRING runs its own ranked test; the test setting does not apply.",
        # %d: biological samples, features used.
        enrich_ranking_value_camera = paste("regression of each feature on the factor over %d biological samples",
            "(features measured in all of them: %d); correlation-adjusted test (camera, correlation estimated)"),
        enrich_ranking_value_camera_pr = paste("regression of each feature on the factor over %d biological samples",
            "(features measured in all of them: %d); pre-ranked test with an assumed correlation of 0.01 (cameraPR)"),
        # KIT-191 (VAL-85 (2); proposed wording, VAL-41). %d: biological samples, features used.
        enrich_ranking_value_camera_floor = paste("regression of each feature on the factor over %d biological samples",
            "(features measured in all of them: %d); correlation-adjusted test, negative correlations counted as zero",
            "(camera, correlation estimated, allow.neg.cor = FALSE)"),
        enrich_ranking_value_permutation = paste("correlation of each feature with the factor over %d biological samples",
            "(features measured in all of them: %d); permutation test of the factor's values (PCGSE)"),
        # KIT-184 (VAL-53 (1), VAL-62; proposed wording, VAL-41): a test with the removed RUV factors in its design.
        # %d: the removed factors, biological samples, residual degrees of freedom, features used.
        enrich_ranking_value_camera_ruv = paste("regression of each feature on the factor and %d removed unwanted factor(s)",
            "over %d biological samples (%d residual degrees of freedom; features measured in all samples: %d);",
            "correlation-adjusted test (camera, correlation estimated)"),
        enrich_ranking_value_camera_pr_ruv = paste("regression of each feature on the factor and %d removed unwanted",
            "factor(s) over %d biological samples (%d residual degrees of freedom; features measured in all samples: %d);",
            "pre-ranked test with an assumed correlation of 0.01 (cameraPR)"),
        enrich_ranking_value_camera_floor_ruv = paste("regression of each feature on the factor and %d removed unwanted",
            "factor(s) over %d biological samples (%d residual degrees of freedom; features measured in all samples: %d);",
            "correlation-adjusted test, negative correlations counted as zero (camera, correlation estimated,",
            "allow.neg.cor = FALSE)"),
        # The words that stand for "an intercept and no other covariate" in a test's settings fragment. %d: the removed
        # factors, the features they were computed on; %s: the SHA-256 of their file; %d: the residual degrees of freedom.
        methods_test_covariates_ruv = paste("an intercept and the %d unwanted factors that the RUV correction removed from",
            "this data set (a basis of the difference between the normalised and the corrected values over the %d features",
            "measured in every run, averaged per biological sample; SHA-256 %s; %d residual degrees of freedom)"),
        methods_test_covariates_ruv_off = paste("an intercept and no other covariate (without the adjustment for the",
            "removed RUV factors, which is optional: variation the correction removed stays in the values tested)"),
        # An approximate set of factors (VAL-58 (6); implementation audit K184-I03), after the fragment above. %s: the
        # share of what the correction removed that lies within the factors, as the tab prints it.
        methods_test_covariates_ruv_approximate = paste0("; approximate: %s of what the correction removed lies within",
            " these factors (runs were removed after the correction), so they do not match the corrected values exactly"),
        methods_test_covariates_model_uncorrected = paste0("; the model was trained on the values before RUV, and the",
            " adjustment was switched on for this result"),
        # The inputs sheet's correction cell, for a model trained on RUV-corrected values, per data set in the model.
        # %d: the factors written; %s: the data set, their status, the SHA-256 of their file.
        input_removed_factors = "; %d unwanted factors recorded as removed from %s (%s; SHA-256 %s)",
        methods_test_name_camera_floor = paste("a competitive gene-set test that allows for the correlation between a",
            "term's features, negative estimates counted as zero (limma camera with allow.neg.cor = FALSE; Wu and Smyth",
            "2012), applied to the regression of each feature's values on the oriented factor"),
        # %d: the number of reorderings, twice.
        methods_test_name_permutation = paste("a competitive gene-set test of each term's mean Fisher-transformed",
            "correlation with the oriented factor against the other features, its p-value from %d random reorderings of",
            "the factor's values across the biological samples (PCGSE's permutation test, Frost et al. 2015; p = (1 + b) /",
            "(1 + %d), reorderings that leave the factor unchanged counted)"),
        # %d: biological samples, identifiers used, identifiers in the right form.
        methods_test_settings_camera_floor = paste("the correlation estimated for each term (negative estimates counted",
            "as zero), moderated variances with an abundance trend, an intercept and no other covariate, features",
            "measured in every one of %d biological samples (%d of %d identifiers in the right form; several features on one",
            "identifier: the one with the largest mean value kept)"),
        # %d: the seed, biological samples, identifiers used, identifiers in the right form.
        methods_test_settings_permutation = paste("seed %d, the factor's values reordered with the model unchanged,",
            "features measured in every one of %d biological samples (%d of %d identifiers in the right form; several features on",
            "one identifier: the one with the largest mean value kept)"),
        methods_test_name_camera = paste("a competitive gene-set test that allows for the correlation between a term's",
            "features (limma camera, the correlation estimated for each term from the residuals; Wu and Smyth 2012),",
            "applied to the regression of each feature's values on the oriented factor"),
        methods_test_name_camera_pr = paste("a competitive gene-set test with the correlation between a term's features",
            "assumed to be 0.01 (limma cameraPR on the moderated t of the regression of each feature's values on the",
            "oriented factor)"),
        methods_test_name_gsea = paste("ranked gene-set enrichment (clusterProfiler GSEA) on each feature's correlation",
            "with the oriented factor"),
        # %d: biological samples, identifiers used, identifiers in the right form.
        methods_test_settings_camera = paste("the correlation estimated for each term (negative estimates kept),",
            "moderated variances with an abundance trend, an intercept and no other covariate, features measured in",
            "every one of %d biological samples (%d of %d identifiers in the right form; several features on one identifier: the",
            "one with the largest mean value kept)"),
        methods_test_settings_camera_pr = paste("the correlation assumed to be 0.01, moderated variances with an",
            "abundance trend, an intercept and no other covariate, features measured in every one of %d biological",
            "samples (%d of %d identifiers in the right form; several features on one identifier: the one with the largest mean",
            "value kept)"),
        # %d: the seed.
        methods_test_settings_gsea = "no random tie-breaking, seed %d",
        # %s: factor, data set, database, the test's name, its settings, release, organism; %d: smallest, largest
        # pathway size, pathways tested.
        methods_enrich_camera = paste("%s in %s: %s pathways were tested with %s, %s, %s, organism %s, pathways with %d",
            "to %d of these identifiers (%d pathways), every pathway kept."),
        methods_enrich_camera_pr = paste("%s in %s: %s pathways were tested with %s, %s, %s, organism %s, pathways with",
            "%d to %d of these identifiers (%d pathways), every pathway kept."),
        methods_enrich_camera_floor = paste("%s in %s: %s pathways were tested with %s, %s, %s, organism %s, pathways",
            "with %d to %d of these identifiers (%d pathways), every pathway kept."),
        methods_enrich_permutation = paste("%s in %s: %s pathways were tested with %s, %s, %s, organism %s, pathways",
            "with %d to %d of these identifiers (%d pathways), every pathway kept."),
        # KIT-191 (5.4): the limits paragraph, its opening, one clause per test used and kind of data set (%s: the test,
        # the kind of simulated data, its rows A and B of the evidence table, the kind's terms of row E (AUDIT-KIT-191-impl
        # I02: gsea's gene-and-protein figure is of block members the model did not use), row E), its closing.
        methods_enrich_limits_tests = paste("The factor was learned from these same data, which none of the tests used",
            "allows for, so the enrichment results are exploratory: features the model was trained on shaped the factor",
            "and tend to be more strongly associated with it than other features even without a biological link, the more",
            "so for factors weaker than the main effect. In a check on simulated data with 12 biological samples (800",
            "simulated studies per data set), at the 5 % level:"),
        methods_enrich_limits_clause = paste("the %s, on %s, called terms with no link to the factor in %s of cases",
            "against values unrelated to the data, terms made only of the most variable features, those the model",
            "selects, in %s, and, on factors weaker than the main effect, %s in up to %s"),
        # KIT-184: the closing in three parts: the values the tests read; for a record whose model was trained on
        # RUV-corrected values, the clause on the removed RUV factors; the adjustment of p-values.
        methods_enrich_limits_end = paste("The correlation-adjusted and permutation tests use only features measured in",
            "every biological sample, which favours abundant features and leaves out features that fall below detection",
            "in some samples, often those that change most. The tests used read each data set's normalised values before",
            "RUV correction, the values the model is trained on by default."),
        # A DRAFT for the owner's wording pass (VAL-41; verbatim in kit-184/wording.md). Printed when the model was trained on
        # RUV-corrected values or any KEGG or Reactome entry has the adjustment (implementation audit K184-I02). The
        # adjustment is optional and off unless chosen (VAL-160). The numbers are the counted simulation's (run
        # 45353248796; kit-184/results.md). The claim is for the kinds of sets the check decided on, with the other null
        # sets of the same simulation printed beside it (VAL-178 (1); K184-I01); the limit with its condition, per data
        # set (genes, proteins in their two compositions, metabolites), with and without the adjustment and with the
        # planted factors (the results audit's K184-R12); identity only where no run was removed after the correction
        # (K184-I03); the correction that was simulated (K184-I06 (b)).
        methods_enrich_limits_ruv = paste("The correlation-adjusted tests can add to their model the unwanted factors the",
            "RUV correction removed from each data set (the adjustment for removed RUV factors, a setting that is off",
            "unless chosen); for a model trained on RUV-corrected values and features measured in every run where no run",
            "was removed after the correction, this is identical to fitting that model (the factor and the removed",
            "factors) to the corrected values; those factors were estimated from the same data and are treated as known.",
            "Each result names the form used: a result without the adjustment tests the values before RUV as they are (its",
            "degrees of freedom are counted correctly; variation the correction removed stays in the values tested), and a",
            "result with it on a model trained on the values before RUV counts a feature for what it shares with the",
            "factor beyond the removed factors. The pre-ranked and permutation tests do not use them: variation the",
            "correction removed stays in the values they rank. In a check on simulated data with 12 biological samples and",
            "2 removed factors (RUV-III with the groups as replicate sets and every feature a control; the earlier correction methods'",
            "choice of controls and of the number of factors was not simulated), with the removed factors in the model,",
            "sets with no link to what was tested, of the kinds the check decided on (random sets, correlated blocks of",
            "features, sets of low-abundance features and sets of features sharing unwanted variation, against a covariate",
            "drawn independently of the data; the first three also against the model's main factor), were called at the",
            "5 % level in at most 5.4 % (95 % interval of that largest figure 4.5 to 6.4 %) of cases; against such a",
            "covariate, sets made only of the most variable features, those the model selects, were called in up to 9.4 %",
            "(6.8 % without the adjustment, 9.8 % had the true unwanted factors been known), a property of the",
            "correlation-adjusted test on such sets, and sets in which half the features truly followed the main factor in",
            "up to 8.6 % (up to 7.0 % without the adjustment, up to 8.5 % had the true unwanted factors been known); true",
            "terms were found more often than without the adjustment. Sets of features that share unwanted variation and",
            "have no link to the simulated biology were called on the model's main factor in at most 4.1 % of cases with",
            "the adjustment when that variation was unrelated to the groups, and, when it followed the groups (correlation",
            "0.6), in 8.1 to 29.6 % with the adjustment (genes 29.6 %, 95 % interval 27.8 to 31.3 %; proteins 11.2 % (sets",
            "of 10 and 30 features) and 13.3 % (sets of 100 included); metabolites 8.1 %; more often for larger sets), 2.0",
            "to 11.2 % without it (genes 2.0 %; proteins 7.3 % (sets of 10 and 30 features) and 11.2 % (sets of 100",
            "included), 95 % interval of the larger figure 9.8 to 12.6 %; metabolites 10.1 %), and 1.6 to 2.8 % had the",
            "true unwanted factors been known."),
        methods_enrich_limits_family = paste("P-values were adjusted within each factor, data set and database (and Gene",
            "Ontology aspect), not across them."),
        # VAL-115 (3): the permutation's floor in its Methods sentence (%s: the exact fraction (1 + d)/(1 + B); %d: the
        # pathways tested, the smallest number BH can call together); the _none form when the floor is above 0.05.
        methods_enrich_permutation_floor = paste("The smallest attainable p-value was %s ((1 + d)/(1 + B), d the",
            "reorderings that left the factor unchanged); of the %d pathways tested, none could be called at a 5 %% false",
            "discovery rate unless at least %d were called together."),
        methods_enrich_permutation_floor_none = paste("The smallest attainable p-value was %s ((1 + d)/(1 + B)), above",
            "0.05, so no pathway could be called at a 5 %% false discovery rate."),
        # %s: factor, data set, database; %d: the number of tests; %s: the tests.
        methods_enrich_several_tests = paste("For %s in %s (%s), %d tests were run (%s); each result is reported, the",
            "tests were not combined, and no adjustment was made across tests."),
        # KIT-191: the evidence sheet's headers.
        col_evidence_kind = "Kind of simulated data",
        col_evidence_test = "Test",
        col_evidence_samples = "Biological samples",
        col_evidence_measure = "Kind of term",
        col_evidence_value = "Measured (5 % level; power as a share)",
        col_evidence_applies = "What the figure applies to",
        col_evidence_source = "Source",
        # KIT-191: the factor-strength sentence's parts and the tests' and evidence rows' names, as the tab words them.
        integrationGuiTexts()[grepl("^enrich_(strength_|test_phrase_|evidence_)", names(integrationGuiTexts()))]
    )
}

#' The record's sheets for an integration record (KIT-142), in the order the workbook writes them.
#' @noRd
INTEGRATION_RECORD_SHEETS <- c("integration_inputs", "integration_matching", "integration_samples",
    "integration_settings", "integration_model", "integration_variance", "integration_results", "integration_outputs",
    "integration_notes", "integration_enrichment", "integration_enrichment_terms")

#' KIT-191 (5.4): the sheet of the evidence table, written after the others only when the record holds a KEGG,
#' Reactome or Gene Ontology entry.
#' @noRd
INTEGRATION_RECORD_EVIDENCE_SHEET <- "integration_enrichment_tests"

# ------------------------------------------------------------------------------------------------
# Small readers that take the record as built (lists, data frames) or as read back from JSON
# (`jsonlite::read_json(simplifyVector = FALSE)`: lists of rows, scalars as length-one vectors).
# ------------------------------------------------------------------------------------------------

#' One value of the record: NA when absent, null or empty; the first element otherwise.
#' @noRd
integrationRecordScalar <- function(value) {
    value <- unlist(value, use.names = FALSE)
    if (!length(value)) NA else value[[1L]]
}

#' A table of the record as a data frame: a data frame as it is; a list of rows (JSON) bound by the union of their
#' names, an absent or null field read as NA.
#' @noRd
integrationRecordFrame <- function(x) {
    if (is.data.frame(x)) return(x)
    if (!is.list(x) || !length(x)) return(data.frame())
    columns <- unique(unlist(lapply(x, names)))
    out <- lapply(stats::setNames(columns, columns), \(column) unlist(lapply(x, \(row) {
        value <- row[[column]]
        if (is.null(value) || !length(value)) NA else unlist(value)[[1L]]
    })))
    as.data.frame(out, stringsAsFactors = FALSE, check.names = FALSE)
}

#' A recorded file's name (its folder left out), or the words for "not recorded".
#' @noRd
integrationRecordBasename <- function(path, texts = integrationRecordTexts()) {
    path <- integrationRecordScalar(path)
    if (is.na(path) || !nzchar(as.character(path))) texts[["not_recorded"]] else basename(as.character(path))
}

#' One entry of a wording table, or `fallback` when the table has no such entry.
#' @noRd
integrationTextOr <- function(texts, key, fallback) if (length(key) == 1L && key %in% names(texts)) texts[[key]] else fallback

#' The integration model's analysis of a record, or NULL.
#' @noRd
integrationRecordAnalysisOf <- function(record) record$analyses[[INTEGRATION_MODEL_OPERATION]]

#' One recorded model parameter's value (decoded), or NULL.
#' @param parameters The recorded parameters (a list of `list(name, value, ...)`).
#' @noRd
integrationRecordParameter <- function(parameters, name) {
    hit <- Filter(\(parameter) identical(integrationRecordScalar(parameter$name), name), parameters %||% list())
    if (!length(hit)) return(NULL)
    decodeWorkflowRecordValue(hit[[1L]]$value)
}

# ------------------------------------------------------------------------------------------------
# What the record holds (KIT-142 item 1).
# ------------------------------------------------------------------------------------------------

#' The status of one setting in the record (KIT-142): `input` for what the data give (the inputs' checksums, the data
#' sets), `user_set` for the uploaded sample match and for any value that differs from its default, else `decided` or
#' `provisional_default` as the parameter table marks its default (`integrationParameterProvisional`, as the Model tab
#' shows it).
#' @param name The parameter.
#' @param value Its recorded value.
#' @param spec `integrationMofaParameterSpec()` or `integrationResultsParameterSpec()`.
#' @param factors For the results' `factors_shown`: the model's factors (every factor shown is the default `all`).
#' @return One of `input`, `user_set`, `decided`, `provisional_default`.
#' @noRd
integrationParameterStatus <- function(name, value, spec, factors = NULL) {
    if (name %in% c("input_manifests", "views")) return("input")
    if (name %in% c("sample_match", "sample_match_table")) return("user_set")
    entry <- spec[[name]]
    if (is.null(entry)) return("user_set")
    default <- entry$default
    if (identical(name, "factors_shown") && identical(default, "all") && !is.null(factors) &&
        identical(as.character(value), as.character(factors))) value <- "all"
    same <- length(value) == length(default) && identical(is.na(value), is.na(default)) &&
        identical(as.character(value[!is.na(value)]), as.character(default[!is.na(default)]))
    if (!same) return("user_set")
    if (integrationParameterProvisional(entry)) "provisional_default" else "decided"
}

#' The confirmation of the sample table, as the record keeps it (KIT-142): when, the saved sample table and the saved
#' match, each with its checksum.
#' @param confirmed The Sample Matching tab's confirmation (`workflow_data$integration_alignment`), or NULL.
#' @return NULL, or `list(confirmed_at, design_file, design_sha256, sample_match_file, sample_match_sha256, samples)`.
#' @noRd
integrationConfirmationRecord <- function(confirmed) {
    if (is.null(confirmed)) return(NULL)
    checksum <- function(path) if (is.character(path) && length(path) == 1L && file.exists(path))
        digest::digest(file = path, algo = "sha256") else NA_character_
    time <- confirmed$confirmed_at
    list(confirmed_at = if (inherits(time, "POSIXt")) format(time, "%Y-%m-%dT%H:%M:%S%z") else NA_character_,
        design_file = confirmed$file %||% NA_character_, design_sha256 = checksum(confirmed$file),
        sample_match_file = confirmed$sample_match_file %||% NA_character_,
        sample_match_sha256 = checksum(confirmed$sample_match_file),
        samples = if (is.data.frame(confirmed$samples)) nrow(confirmed$samples) else NA_integer_)
}

#' Keep a saved Results publication with the model it was made from (KIT-142): the publication's label and identity,
#' the Results settings, the time, every table and figure with its checksum, the factors' relation to the groups and
#' the claim limit's facts, under the model's entry of `snapshot$exports` (the record reads them there). A publication
#' made from a model that is no longer the latest is not kept. KIT-152 (audit ENG-15): with them what the further
#' figures show and every map's settings, as plain lists (`outputs`), and the top features' values and each map's
#' coordinates as tables of the integration store, only their references on the head (`output_tables`), for the replay's
#' comparison.
#' @param manager The integration owner.
#' @param model_reference The model product's reference.
#' @param results `integrationResults()`'s value.
#' @param files The saved files by kind (`tables`, `figures`: their paths).
#' @param identity The publication's identity.
#' @return TRUE when kept, invisibly.
#' @noRd
integrationRecordResultsPublication <- function(manager, model_reference, results, files, identity) {
    withWorkflowStateScope(manager, function() {
        context <- manager$.context
        snapshot <- context$snapshot
        export <- snapshot$exports[[INTEGRATION_MODEL_OPERATION]]
        if (is.null(export) || !identical(export$reference$entity_id, model_reference$entity_id)) return(invisible(FALSE))
        # Plain lists and vectors only: a reopened store refuses any object (a data frame) among the head's roots.
        listed <- function(paths) list(file = basename(paths),
            sha256 = vapply(paths, \(path) digest::digest(file = path, algo = "sha256"), character(1), USE.NAMES = FALSE))
        export$results <- list(label = INTEGRATION_RESULTS_LABEL, identity = identity, model_entity_id = model_reference$entity_id,
            parameters = results$parameters, factors = results$factors,
            saved_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), tables = listed(files$tables), figures = listed(files$figures),
            association = as.list(results$association),
            claim = list(group_corrected = results$claim$group_corrected, corrections = as.list(results$claim$corrections),
                uncorrected = isTRUE(results$claim$uncorrected)),
            outputs = integrationOutputsRecord(results), output_tables = integrationStoreOutputTables(context, results))
        # UX review G1-24: every factor's relation to the group, when the saved table holds only some.
        if (!is.null(results$advisory_association)) export$results$advisory_association <- as.list(results$advisory_association)
        # KIT-443 (PRE-2): the pairing table, when a batch was declared; absent otherwise.
        if (!is.null(results$pairing_association)) export$results$pairing_association <- as.list(results$pairing_association)
        snapshot$exports[[INTEGRATION_MODEL_OPERATION]] <- export
        publishWorkflowStateHead(context, snapshot)
        invisible(TRUE)
    })
}

#' What the further figures of a saved publication show (KIT-152; audits ENG-15, SCI-15 to SCI-17), as the head keeps it:
#' plain lists of plain values only.
#' @param results `integrationResults()`'s value.
#' @return `list(feature_values, top_features, value_scales = list(view, scale), heatmap_scaling, maps)`: `maps` per map
#'   drawn its settings and the software's warnings (`notes`).
#' @noRd
integrationOutputsRecord <- function(results) {
    p <- results$parameters
    maps <- lapply(Filter(function(map) is.null(map$refusal), results$maps), function(map)
        c(map$settings, list(notes = as.character(map$notes))))
    list(feature_values = p$feature_values, top_features = p$top_features,
        value_scales = list(view = as.character(results$value_scales$view), scale = as.character(results$value_scales$scale)),
        heatmap_scaling = p$heatmap_scaling, maps = maps)
}

#' Keep the further figures' tables in the integration store (KIT-152; ENG-15): the top features' values and each
#' map's coordinates, each a table of the store (`saveWorkflowOwnedTable`; the same table is the same entity).
#' @param context The owner's context (in its state scope).
#' @param results `integrationResults()`'s value.
#' @return Named list of table references (`feature_values`, `map_umap`, `map_tsne`).
#' @noRd
integrationStoreOutputTables <- function(context, results) {
    out <- list(feature_values = saveWorkflowOwnedTable(context, results$feature_values))
    for (method in names(results$maps)) {
        map <- results$maps[[method]]
        if (is.null(map$refusal)) out[[paste0("map_", method)]] <- saveWorkflowOwnedTable(context, map$coordinates)
    }
    out
}

#' The further figures' tables of the latest saved publication, read from the store (KIT-152; for the replay's
#' comparison, before the store is closed).
#' @param manager The integration owner.
#' @return Named list of data frames (`feature_values`, `map_umap`, `map_tsne`), or NULL when none were kept.
#' @noRd
integrationRecordedOutputs <- function(manager) {
    tables <- manager$.context$snapshot$exports[[INTEGRATION_MODEL_OPERATION]]$results$output_tables
    if (!length(tables)) return(NULL)
    withWorkflowStateScope(manager, function() lapply(tables, function(reference) materializeWorkflowTable(manager$.context,
        reference)))
}

#' The integration block of the model's analysis in the record (KIT-142), and each model setting's status: called by
#' `buildWorkflowAnalysisRecord` for an integration store only, so the omics' records are as before.
#' @param manager The integration owner.
#' @param analysis The model's analysis as `workflowRecordExportAnalysis` lists it.
#' @param export The accepted model (`snapshot$exports$integration_mofa_model`).
#' @return The analysis with `status` and `settled_by` on each parameter (the uploaded match's provenance `user_set`)
#'   and the block `integration`.
#' @noRd
integrationRecordAnalysis <- function(manager, analysis, export) {
    spec <- integrationMofaParameterSpec()
    parameters <- export$parameters
    analysis$parameters <- lapply(analysis$parameters, function(parameter) {
        name <- parameter$name
        # KIT-063 item A's match is the user's own table; it has no default to compare with (it was "unknown").
        if (name %in% c("sample_match", "sample_match_table")) parameter$provenance <- "user_set"
        c(parameter, list(status = integrationParameterStatus(name, parameters[[name]], spec),
            settled_by = spec[[name]]$settled_by %||% NA_character_))
    })
    context <- manager$.context
    value <- tryCatch(hydrateSavedWorkflowEntity(context$store, export$reference)$value, error = function(error) NULL)
    object <- tryCatch(withWorkflowStateScope(manager, function() readWorkflowExecutionComponents(manager, export$source,
        fields = "inputs")), error = function(error) NULL)
    if (!is.list(value) || is.null(object)) {
        analysis$integration <- list(schema = "multischolar.integration_record.v1", complete = FALSE)
        return(analysis)
    }
    views <- as.character(parameters$views)
    # KIT-153: the matrix the model used (`input_matrix`) decides the claim limit and each input's values.
    input_matrix <- parameters$input_matrix
    corrected <- integrationGroupCorrectedViews(object, views, input_matrix)
    available <- integrationCorrectedViewNames(object)
    gui <- integrationGuiTexts()
    inputs <- lapply(unname(object@inputs), function(entry) {
        manifest <- entry$manifest
        list(omic = entry$omic, views = as.character(entry$views), views_in_model = intersect(as.character(entry$views), views),
            manifest_path = entry$path, manifest_sha256 = entry$manifest_sha256,
            workflow = integrationGuiScalar(manifest$workflow), matrix_role = integrationGuiScalar(manifest$matrix_role),
            matrix_used = if (is.null(input_matrix)) NA_character_ else input_matrix,
            corrected_available = any(as.character(entry$views) %in% available),
            scale = integrationGuiScalar(manifest$scale), source_state = integrationGuiScalar(manifest$source_state$name),
            biological_sample_column = entry$biological_sample_column, correction = manifest$correction,
            correction_text = integrationCorrectionText(manifest, gui),
            group_corrected = any(corrected[intersect(as.character(entry$views), views)]),
            # KIT-184: the removed unwanted factors of each of the omic's data sets in the model (their number, status,
            # share, features and the SHA-256 of their file; never the factors themselves).
            removed_factors = lapply(entry$removed_factors[intersect(names(entry$removed_factors), views)],
                function(removed) removed[c("k", "status", "share", "features", "sha256")]))
    })
    match <- parameters$sample_match_table
    iterations <- as.integer(value$elbo$iterations)
    stopped_by <- value$elbo$stopped_by %||% NA_character_
    if (is.na(stopped_by)) stopped_by <- integrationStoppedBy(iterations, parameters$maxiter)
    results <- export$results
    if (!is.null(results)) {
        # KIT-152: the further figures' tables stay in the store; the record keeps what they show and their settings.
        results$output_tables <- NULL
        for (name in c("tables", "figures", "association", if (!is.null(results$pairing_association)) "pairing_association")) {
            results[[name]] <- as.data.frame(results[[name]], stringsAsFactors = FALSE)
        }
        results_spec <- integrationResultsParameterSpec()
        results$parameters <- lapply(names(results$parameters), function(name) list(name = name,
            value = encodeWorkflowRecordValue(results$parameters[[name]]),
            status = integrationParameterStatus(name, results$parameters[[name]], results_spec, results$factors),
            settled_by = results_spec[[name]]$settled_by %||% NA_character_))
    }
    every_factor <- if (!is.null(export$results$advisory_association)) {
        as.data.frame(export$results$advisory_association, stringsAsFactors = FALSE)
    }
    results[["advisory_association"]] <- NULL
    advisories <- lapply(integrationModelAdvisories(value, gui, every_factor %||% if (!is.null(results)) results$association),
        function(advisory) advisory[c("kind", "sentence", "detail")])
    if (length(value$notes)) advisories <- c(advisories, list(list(kind = "few_samples",
        sentence = sprintf(integrationRecordTexts()[["note_few_samples"]], as.integer(value$shared_samples),
            INTEGRATION_FEW_SAMPLES), detail = paste(value$notes, collapse = " "))))
    # VAL-1214: computed from the trained model's samples and factors by the Model tab's condition (MOFA2 gives its own after).
    many <- integrationFactorSampleLimit(nrow(value$samples), parameters$num_factors)
    if (!is.null(many)) advisories <- c(advisories, list(list(kind = "factors_many_for_samples",
        sentence = sprintf(integrationRecordTexts()[["note_factors_many"]], many$factors, many$samples, many$limit), detail = NA_character_)))
    claim_facts <- list(group_corrected = names(corrected)[corrected],
        corrections = vapply(object@inputs, function(entry) integrationCorrectionText(entry$manifest, gui), character(1)),
        uncorrected = identical(input_matrix, "uncorrected"))
    analysis$integration <- list(schema = "multischolar.integration_record.v1", complete = TRUE,
        inputs = inputs,
        matching = list(rule = if (is.null(match)) "saved_names" else "user_table",
            sample_match_sha256 = parameters$sample_match %||% NA_character_,
            runs_changed = if (is.null(match)) 0L else length(match$run), table = match,
            technical_replicates = parameters$technical_replicates, internal_standards = parameters$internal_standards,
            missing_samples = parameters$missing_samples, samples = value$samples, view_summary = value$view_summary,
            shared_samples = as.integer(value$shared_samples), confirmation = export$confirmation),
        model = list(entity_id = export$reference$entity_id,
            identity_sha256 = digest::digest(export$reference$identity, algo = "sha256"),
            model_file_sha256 = value$model_file$sha256 %||% NA_character_, model_file_bytes = value$model_file$size %||% NA_real_,
            precision = parameters$precision, iterations = iterations, maxiter = as.integer(parameters$maxiter),
            # KIT-151 (INT-15): stopped by the convergence rule or at the limit, as the product keeps it.
            stopped_by = stopped_by, converged = identical(stopped_by, "convergence_rule"),
            # KIT-151 (INT-14): the models trained, one per seed, and each factor's agreement across them.
            seeds = value$seeds$seeds, seed_models = value$seeds$models, stability = value$seeds$stability,
            # KIT-240 (VAL-221 (1)): the reported model's rank among the seeds by final ELBO (NULL when not known).
            elbo_rank = value$seeds$elbo_rank,
            factors_requested = as.integer(parameters$num_factors), factors_kept = ncol(value$factors) - 1L,
            elbo_last = value$elbo$last, variance_total = value$variance_total, versions = value$versions,
            # MOFA2's data, model and training options as trained (every one, the defaults included), encoded exactly.
            mofa2_options = encodeWorkflowRecordValue(value$options)),
        results = results,
        advisories = advisories,
        claim_limit = list(applies = any(corrected), group_corrected = claim_facts$group_corrected,
            uncorrected = claim_facts$uncorrected, text = integrationClaimLimitText(list(claim = claim_facts), gui)),
        # KIT-141: the enrichments of the factors (references stay in the store; the record keeps their facts and terms).
        enrichment = integrationRecordEnrichmentBlock(context, export))
    # KIT-349: the leave-out check's design and cut-offs, for the Methods text (absent for a model without the check).
    support <- value$support
    if (!is.null(support)) {
        analysis$integration$model$support <- list(unit = support$unit, folds = support$folds, refits = support$refits,
            failed = support$failed, enabled = isTRUE(support$enabled), min_median = support$rule$min_median,
            min_lowest = support$rule$min_lowest,
            # VAL-863: the single-sample flag's rule, its limit at each n, the seed and the number of draws.
            sample_share_rule = support$rule$sample_share_rule, sample_share_quantile = support$rule$sample_share_quantile,
            sample_share_limits = as.list(support$rule$sample_share_limits), null_seed = support$rule$null_seed,
            null_draws = support$rule$null_draws,
            # KIT-413 (VAL-913): the provisional batch-share limit in force and the largest share left out in one refit,
            # from the model only (NULL, recorded as null, for a model trained before they were stored).
            max_batch_share = support$rule$max_batch_share, left_out_max = support$left_out_max)
    }
    analysis
}

# ------------------------------------------------------------------------------------------------
# The record in words (KIT-142 item 3): the tables, the study parameters, the methods paragraph.
# ------------------------------------------------------------------------------------------------

#' The integration record as the tables people read (KIT-142): one source for the workbook's integration sheets and the
#' report. Every header is from `integrationRecordTexts()`.
#' @param record An analysis record of an integration store (built or read from JSON).
#' @return Named list of data frames (`INTEGRATION_RECORD_SHEETS`); empty list without an integration model.
#' @noRd
integrationRecordTables <- function(record, texts = integrationRecordTexts()) {
    analysis <- integrationRecordAnalysisOf(record)
    block <- analysis$integration
    if (is.null(block) || !isTRUE(integrationRecordScalar(block$complete))) return(list())
    s <- integrationRecordScalar
    word <- function(value) if (isTRUE(as.logical(s(value)))) texts[["yes"]] else texts[["no"]]
    text <- function(value) { value <- s(value); if (is.na(value)) texts[["not_recorded"]] else as.character(value) }
    framed <- function(names, rows) stats::setNames(as.data.frame(rows, stringsAsFactors = FALSE), names)
    # KIT-184: for a model trained on RUV-corrected values the correction cell names each data set's removed factors.
    removed_text <- function(input) {
        if (!identical(integrationRecordValuesKey(input), "values_corrected")) return("")
        removed <- input$removed_factors %||% list()
        paste(vapply(names(removed), function(view) sprintf(texts[["input_removed_factors"]], as.integer(s(removed[[view]]$k)),
            view, as.character(s(removed[[view]]$status)), as.character(s(removed[[view]]$sha256))), character(1)),
            collapse = "")
    }
    inputs <- lapply(block$inputs, function(input) data.frame(omic = s(input$omic),
        views = paste(unlist(input$views_in_model), collapse = ", "),
        values = texts[[integrationRecordValuesKey(input)]],
        correction = paste0(text(input$correction_text), removed_text(input)), group_corrected = word(input$group_corrected),
        checksum = text(input$manifest_sha256), stringsAsFactors = FALSE))
    inputs <- do.call(rbind, inputs)
    names(inputs) <- unname(texts[c("col_omic", "col_datasets_in_model", "col_values", "col_correction",
        "col_group_corrected", "col_checksum")])
    m <- block$matching
    confirmation <- m$confirmation
    matching <- framed(unname(texts[c("col_field", "col_value")]), list(
        c(texts[["match_rule"]], texts[["match_table_checksum"]], texts[["match_samples"]], texts[["match_shared"]],
            texts[["match_confirmed_at"]], texts[["match_design_file"]], texts[["match_design_checksum"]], texts[["match_file"]]),
        c(if (identical(s(m$rule), "user_table")) sprintf(texts[["match_rule_user"]], as.integer(s(m$runs_changed))) else
            texts[["match_rule_saved"]], text(m$sample_match_sha256), as.character(nrow(integrationRecordFrame(m$samples))),
            text(m$shared_samples), text(confirmation$confirmed_at), integrationRecordBasename(confirmation$design_file, texts),
            text(confirmation$design_sha256), integrationRecordBasename(confirmation$sample_match_file, texts))))
    samples <- integrationRecordFrame(m$samples)
    status_word <- function(status) integrationTextOr(texts, paste0("status_", s(status)), text(status))
    model_labels <- workflowParameterLabels[[INTEGRATION_MODEL_OPERATION]]
    setting <- function(applies, parameter, label) data.frame(applies = applies, setting = label,
        name = as.character(s(parameter$name)), value = workflowRecordValueText(parameter$value),
        status = status_word(parameter$status), settled_by = text(parameter$settled_by), stringsAsFactors = FALSE)
    settings <- lapply(analysis$parameters, function(parameter) {
        name <- as.character(s(parameter$name))
        if (identical(name, "sample_match_table")) return(NULL)
        setting(texts[["applies_model"]], parameter, model_labels[[name]] %||% name)
    })
    results <- block$results
    for (parameter in results$parameters %||% list()) {
        settings[[length(settings) + 1L]] <- setting(texts[["applies_results"]], parameter, as.character(s(parameter$name)))
    }
    # VAL-1206 APP-02: the pairing test's own rows when it ran (it has no setting of its own: the data and the design fix it).
    pairing <- integrationRecordPairingFacts(results)
    if (!is.null(pairing)) {
        adjust <- as.character(integrationRecordParameter(results$parameters, "p_adjust_method"))
        row <- function(key, name, value) data.frame(applies = texts[["applies_results"]], setting = texts[[key]], name = name,
            value = value, status = status_word("input"), settled_by = texts[["pairing_setting_settled_by"]], stringsAsFactors = FALSE)
        settings <- c(settings, list(
            row("pairing_setting_test", "pairing_test", texts[["pairing_setting_test_value"]]),
            row("pairing_setting_arrangements", "pairing_arrangements", pairing$arrangements),
            row("pairing_setting_floor", "pairing_p_floor", pairing$floor),
            row("pairing_setting_adjust", "pairing_p_adjust", sprintf("%s (over %d factors)", adjust, pairing$adjusted_over))))
    }
    settings <- do.call(rbind, Filter(Negate(is.null), settings))
    names(settings) <- unname(texts[c("col_applies_to", "col_setting", "col_name", "col_value", "col_status", "col_settled_by")])
    model <- block$model
    versions <- model$versions
    model_table <- framed(unname(texts[c("col_field", "col_value")]), list(
        unname(texts[c("model_mofa2", "model_mofapy2", "model_python", "model_r", "model_reticulate", "model_precision",
            "model_iterations", "model_settled", "model_factors", "model_seeds", "model_checksum", "model_bytes",
            "model_entity", "model_identity")]),
        c(text(versions$MOFA2), text(versions$mofapy2), text(versions$python), text(versions$R), text(versions$reticulate),
            text(model$precision), sprintf("%s (%s)", text(model$iterations), text(model$maxiter)), word(model$converged),
            sprintf(texts[["model_factors_value"]], as.integer(s(model$factors_kept)), as.integer(s(model$factors_requested))),
            if (length(unlist(model$seeds))) sprintf(texts[["model_seeds_value"]], length(unlist(model$seeds)),
                paste(unlist(model$seeds), collapse = ", ")) else texts[["not_recorded"]],
            text(model$model_file_sha256), text(model$model_file_bytes), text(model$entity_id), text(model$identity_sha256))))
    # A record saved while the model was out of date says so in the workbook too.
    if (isTRUE(as.logical(s(block$model_table_changed)))) {
        model_table <- rbind(model_table, stats::setNames(data.frame(texts[["model_table_changed_field"]],
            texts[["methods_table_changed"]], stringsAsFactors = FALSE), names(model_table)))
    }
    variance <- integrationRecordFrame(model$variance_total)
    variance <- if (nrow(variance)) data.frame(variance$view, sprintf("%.2f", as.numeric(variance$r2_percent)),
        stringsAsFactors = FALSE) else data.frame(character(), character())
    names(variance) <- unname(texts[c("col_view", "col_variance")])
    listed <- function(x) { x <- integrationRecordFrame(x); if (nrow(x)) data.frame(x$file, x$sha256, stringsAsFactors = FALSE) else NULL }
    files <- rbind(listed(results$tables), listed(results$figures)) %||% data.frame(character(), character())
    names(files) <- unname(texts[c("col_file", "col_checksum")])
    notes <- c(vapply(block$advisories %||% list(), \(advisory) as.character(s(advisory$sentence)), character(1)),
        as.character(unlist(block$claim_limit$text)))
    notes <- framed(texts[["col_note"]], list(notes))
    enrichment <- integrationRecordEnrichmentTables(block, texts)
    out <- list(integration_inputs = inputs, integration_matching = matching, integration_samples = samples,
        integration_settings = settings, integration_model = model_table, integration_variance = variance,
        integration_results = files, integration_outputs = integrationRecordOutputsTable(block, texts),
        integration_notes = notes, integration_enrichment = enrichment$summary,
        integration_enrichment_terms = enrichment$terms)
    out <- out[INTEGRATION_RECORD_SHEETS]
    # KIT-191 (5.4): with a KEGG, Reactome or Gene Ontology entry, how each offered test behaved in KIT-183's check.
    pathway <- Filter(function(entry) isTRUE(as.logical(s(entry$complete))) && !identical(s(entry$database), "string"),
        block$enrichment %||% list())
    if (length(pathway)) out[[INTEGRATION_RECORD_EVIDENCE_SHEET]] <- integrationRecordEvidenceTable(texts)
    out
}

#' Which values an input gave the model, as the key of its words (KIT-153): `values_corrected` (the RUV-corrected
#' matrix), `values_uncorrected_available` (the normalised matrix, the omic's corrected one not used) or
#' `values_normalised`. A record made before KIT-153 (no `matrix_used`) is read by the manifest's role, as before.
#' @param input One input of the record's integration block.
#' @noRd
integrationRecordValuesKey <- function(input) {
    s <- integrationRecordScalar
    used <- s(input$matrix_used)
    if (is.na(used)) used <- if (identical(s(input$matrix_role), "corrected")) "ruv_corrected" else "uncorrected"
    if (identical(used, "ruv_corrected")) return("values_corrected")
    if (isTRUE(as.logical(s(input$corrected_available)))) "values_uncorrected_available" else "values_normalised"
}

#' The scales of the values given to the model, in words, from the record (KIT-152): "data set: scale" per data set.
#' @param outputs The record's `results$outputs`.
#' @noRd
integrationRecordScaleText <- function(outputs, texts = integrationRecordTexts()) {
    views <- as.character(unlist(outputs$value_scales$view))
    scales <- as.character(unlist(outputs$value_scales$scale))
    words <- vapply(scales, function(scale) integrationTextOr(texts, paste0("scale_", scale), scale), character(1))
    paste(sprintf(texts[["scale_item"]], views, words), collapse = "; ")
}

#' The further figures of the saved results as the record's table (KIT-152; ENG-15): one row per figure, what it
#' shows and its settings; the maps only when drawn, then the caution about them. No row without saved results, or for
#' results saved before KIT-152.
#' @param block The record's integration block.
#' @return `data.frame` with the headers `col_output`, `col_shows`, `col_settings`.
#' @noRd
integrationRecordOutputsTable <- function(block, texts = integrationRecordTexts()) {
    s <- integrationRecordScalar
    outputs <- block$results$outputs
    rows <- list()
    if (!is.null(outputs)) {
        heatmap <- as.character(s(outputs$heatmap_scaling))
        rows <- list(c(texts[["out_pairs"]], texts[["out_pairs_shows"]], ""),
            c(texts[["out_top"]], sprintf(texts[["out_top_shows"]], as.integer(s(outputs$top_features))), ""),
            c(texts[["out_scatter"]], sprintf(texts[["out_scatter_shows"]], integrationRecordScaleText(outputs, texts)), ""),
            c(texts[["out_heatmap"]], integrationTextOr(texts, paste0("out_heatmap_shows_", heatmap), heatmap), ""))
        maps <- outputs$maps %||% list()
        for (method in intersect(c("umap", "tsne"), names(maps))) {
            m <- maps[[method]]
            settings <- if (method == "umap") sprintf(texts[["out_umap_settings"]], s(m$version), as.integer(s(m$n_neighbors)),
                format(s(m$min_dist)), as.integer(s(m$n_epochs)), s(m$init), as.integer(s(m$seed))) else
                sprintf(texts[["out_tsne_settings"]], s(m$version), format(s(m$perplexity)), as.integer(s(m$max_iter)),
                    as.integer(s(m$seed)))
            rows[[length(rows) + 1L]] <- c(texts[[paste0("out_map_", method)]],
                sprintf(texts[["out_map_shows"]], as.integer(s(m$factors)), as.integer(s(m$samples))), settings)
        }
        if (length(maps)) {
            samples <- as.integer(s(maps[[1L]]$samples))
            corrected <- as.character(unlist(block$claim_limit$group_corrected))
            caution <- integrationMapCaution(list(claim = list(group_corrected = corrected)), samples, names(maps))
            rows[[length(rows) + 1L]] <- c(texts[["out_caution"]], paste(caution, collapse = " "), "")
        }
    }
    table <- if (length(rows)) as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE) else
        data.frame(character(), character(), character(), stringsAsFactors = FALSE)
    names(table) <- unname(texts[c("col_output", "col_shows", "col_settings")])
    rownames(table) <- NULL
    table
}

#' The methods paragraph of an integration record (KIT-142): a draft for the user, stating the facts the record holds
#' (the data sets and their corrections, the software and its precision, how samples were matched, what happens before
#' the model, the model's settings and training, the factor-group statistic, the claim limit, and which settings were
#' provisional defaults or changed). Every value is read from the record.
#' @param record An analysis record of an integration store (built or read from JSON).
#' @return One string; NA without an integration model.
#' @noRd
integrationMethodsText <- function(record, texts = integrationRecordTexts()) {
    analysis <- integrationRecordAnalysisOf(record)
    block <- analysis$integration
    if (is.null(block) || !isTRUE(integrationRecordScalar(block$complete))) return(NA_character_)
    s <- integrationRecordScalar
    p <- function(name) integrationRecordParameter(analysis$parameters, name)
    used <- Filter(\(input) length(unlist(input$views_in_model)) > 0L, block$inputs)
    # KIT-153: the values each input gave the model (`integrationRecordValuesKey`).
    items <- vapply(used, function(input) sprintf(texts[["methods_input_item"]], s(input$omic),
        paste(unlist(input$views_in_model), collapse = ", "),
        switch(integrationRecordValuesKey(input),
            values_corrected = sprintf(texts[["methods_input_corrected"]], s(input$correction_text)),
            values_uncorrected_available = sprintf(texts[["methods_input_uncorrected_available"]], s(input$correction_text)),
            texts[["methods_input_normalised"]])), character(1))
    views <- unlist(lapply(used, \(input) unlist(input$views_in_model)))
    model <- block$model
    versions <- model$versions
    version <- function(x) { x <- s(x); if (is.na(x)) texts[["not_recorded"]] else sub(" .*$", "", as.character(x)) }
    m <- block$matching
    sentences <- c(
        if (isTRUE(as.logical(s(block$model_table_changed)))) texts[["methods_table_changed"]],
        sprintf(texts[["methods_inputs"]], length(views), length(used), paste(items, collapse = "; ")),
        sprintf(texts[["methods_software"]], version(versions$MOFA2), version(versions$mofapy2), version(versions$python),
            version(versions$R), as.character(s(model$precision))),
        if (identical(s(m$rule), "user_table")) sprintf(texts[["methods_matching_user"]], as.integer(s(m$runs_changed)),
            s(m$sample_match_sha256)) else texts[["methods_matching_saved"]])
    if (identical(p("technical_replicates"), "average")) sentences <- c(sentences, texts[["methods_replicates_average"]])
    summary <- integrationRecordFrame(m$view_summary)
    standards <- if (nrow(summary)) sum(as.integer(summary$internal_standards_dropped), na.rm = TRUE) else 0L
    # KIT-151 (INT-12): with a feature selection, the observed share and the selection rule.
    selection <- as.character(p("feature_selection"))
    selected <- selection %in% c("top_variance", "variance_above_trend")
    samples_n <- nrow(integrationRecordFrame(m$samples))
    fraction <- as.numeric(p("min_observed_fraction"))
    sparse <- if (selected && !is.na(fraction)) sprintf(texts[["methods_sparse_selected"]],
        integrationMinObserved(list(feature_selection = selection, min_observed_fraction = fraction), samples_n), samples_n,
        format(fraction)) else texts[["methods_sparse"]]
    # KIT-349 (VAL-853, VAL-855): the RNA minimum-expression rule and the removal before training, when they applied.
    rna <- if (nrow(summary) && "low_expression_dropped" %in% names(summary)) summary[summary$omic %in% "transcriptomics", , drop = FALSE]
    expression <- if (identical(as.character(p("min_expression")), "rna_log2cpm") && !is.null(rna) && nrow(rna)) {
        sprintf(texts[["methods_min_expression"]], format(INTEGRATION_RNA_MIN_LOG2CPM),
            integrationMinExpressionSamples(integrationRecordFrame(m$samples)$group),
            paste(sprintf("%s %d", rna$view, as.integer(rna$low_expression_dropped)), collapse = ", "))
    }
    removed <- as.character(p("remove_before_training"))
    removal <- if (length(removed) == 1L && removed %in% INTEGRATION_GROUP_REMOVALS) {
        sprintf(texts[["methods_remove_before_training"]], texts[[paste0("methods_remove_", removed)]])
    }
    sentences <- c(sentences,
        if (identical(p("internal_standards"), "drop")) sprintf(texts[["methods_standards_drop"]], standards) else
            texts[["methods_standards_keep"]],
        integrationTextOr(texts, paste0("methods_missing_", p("missing_samples")), NULL),
        sparse, expression, removal,
        paste(if (selected) sprintf(texts[[paste0("methods_selection_", selection)]], as.integer(p("features_per_view")),
            as.integer(p("features_per_view"))) else texts[["methods_selection_none"]],
            integrationTextOr(texts, paste0("methods_scaling_", p("scaling")), as.character(p("scaling"))), sep = ", "),
        sprintf(texts[["methods_model"]], as.integer(p("num_factors")), as.character(p("convergence_mode")),
            as.integer(p("maxiter")), as.integer(p("seed")), if (isTRUE(p("scale_views"))) texts[["yes"]] else texts[["no"]],
            if (isTRUE(p("center_groups"))) texts[["yes"]] else texts[["no"]]),
        if (isTRUE(p("scale_views")) && identical(p("scaling"), "feature_zscore")) texts[["methods_scale_views_no_effect"]],
        if (isTRUE(as.logical(s(model$converged)))) sprintf(texts[["methods_trained_settled"]], as.integer(s(model$iterations)),
            as.integer(s(model$factors_kept)), nrow(integrationRecordFrame(m$samples)), as.integer(s(m$shared_samples))) else
            sprintf(texts[["methods_trained_not_settled"]], as.integer(s(model$maxiter)), as.integer(s(model$factors_kept)),
                nrow(integrationRecordFrame(m$samples)), as.integer(s(m$shared_samples))))
    # KIT-151 (INT-17): whether training ran with the maths library pinned (nothing said for a model without the fact).
    pin <- versions$maths_pin
    if (!is.null(pin) && !is.na(s(pin$applied))) {
        sentences <- c(sentences, if (isTRUE(as.logical(s(pin$applied)))) sprintf(texts[["methods_pin_applied"]],
            paste(sprintf("%s=%s", names(pin$variables), vapply(pin$variables, \(x) as.character(s(x)), character(1))),
                collapse = ", ")) else sprintf(texts[["methods_pin_not_applied"]], as.character(s(pin$reason))))
    }
    # KIT-151 (INT-14, audit SCI-20): how many models were trained, from which seeds, and each factor's agreement.
    seeds <- as.integer(unlist(model$seeds))
    stability <- integrationRecordFrame(model$stability)
    if (length(seeds) > 1L && nrow(stability)) {
        sentences <- c(sentences, sprintf(texts[["methods_seeds"]], length(seeds), seeds[[1L]], seeds[[length(seeds)]],
            seeds[[1L]], paste(sprintf("%s %.3f", stability$factor, as.numeric(stability$agreement_lowest)), collapse = ", ")),
            texts[["methods_seeds_limit"]],
            # KIT-348 (E4): what the agreement across seeds does and does not show.
            integrationStabilityStatement(stability, integrationGuiTexts()))
    } else if (length(seeds) == 1L) {
        sentences <- c(sentences, sprintf(texts[["methods_seeds_single"]], seeds[[1L]]))
    }
    # KIT-240 (VAL-221 (1)): the reported model's rank by final ELBO (nothing said for a model without the rank).
    rank <- model$elbo_rank
    if (length(seeds) > 1L && length(rank) && !is.na(s(rank$rank))) {
        sentences <- c(sentences, sprintf(texts[["methods_seeds_elbo"]], as.integer(s(rank$rank)), as.integer(s(rank$of)),
            integrationElboText(s(rank$below_best)), integrationElboText(s(rank$range))), texts[["methods_seeds_elbo_slack"]])
    }
    # KIT-349: the leave-out check of the factors (nothing said for a model without it).
    support <- model$support
    if (!is.null(support) && identical(as.logical(s(support$enabled)), FALSE)) {
        sentences <- c(sentences, texts[["methods_support_off"]])
    } else if (!is.null(support) && isTRUE(as.integer(s(support$refits)) > 0L)) {
        unit <- as.character(s(support$unit))
        folds <- suppressWarnings(as.integer(s(support$folds)))
        left_out <- if (!is.na(folds)) sprintf(texts[[paste0("methods_support_fold_", unit)]], folds) else
            texts[[paste0("methods_support_", unit)]]
        sentences <- c(sentences, sprintf(texts[["methods_support"]], as.integer(s(support$refits)), left_out,
            sprintf("%.2f", as.numeric(s(support$min_median))), sprintf("%.2f", as.numeric(s(support$min_lowest)))))
    }
    results <- block$results
    if (!is.null(results)) {
        adjust <- integrationRecordParameter(results$parameters, "p_adjust_method")
        test <- integrationRecordParameter(results$parameters, "association_test")
        untested <- integrationRecordUntested(results, texts)
        sentences <- c(sentences, untested %||% sprintf(texts[[switch(if (length(test) == 1L) as.character(test) else "",
            kruskal_wallis = "methods_association_kruskal_wallis", permutation = "methods_association_permutation",
            "methods_association")]], integrationTextOr(integrationGuiTexts(), paste0("padjust_", adjust), as.character(adjust))))
        # No test, but the tables still hold the share between groups: say what it is.
        shares <- integrationRecordFrame(results$advisory_association %||% results$association)$r2_percent
        if (!is.null(untested) && any(!is.na(unlist(shares)))) sentences <- c(sentences, texts[["methods_untested_share"]])
        # VAL-1206 APP-02: the pairing test, when it ran (nothing said for a record without it or with it not run).
        pairing <- integrationRecordPairingFacts(results)
        if (!is.null(pairing)) sentences <- c(sentences, sprintf(texts[["methods_pairing"]], pairing$arrangements, pairing$floor,
            if (pairing$adjusted_over == 1L) "1 factor" else sprintf("%d factors", pairing$adjusted_over),
            integrationTextOr(integrationGuiTexts(), paste0("padjust_", adjust), as.character(adjust))),
            if (!is.null(pairing$named)) sprintf(texts[["methods_pairing_shares"]], pairing$named))
        sentences <- c(sentences, integrationMethodsOutputs(results$outputs, block$claim_limit, texts))
    }
    # KIT-141: the enrichment of the factors.
    sentences <- c(sentences, integrationMethodsEnrichment(block, texts))
    claim <- block$claim_limit
    # "Learned without the groups" is not so when the group means were removed before training.
    sentences <- c(sentences, if (isTRUE(as.logical(s(claim$applies))))
        sprintf(texts[["methods_claim_limit"]], paste(unlist(claim$group_corrected), collapse = ", ")) else
            if (!any(removed %in% INTEGRATION_GROUP_REMOVALS)) texts[["methods_claim_none"]])
    # KIT-153: the uncorrected matrices' caution.
    if (isTRUE(as.logical(s(claim$uncorrected)))) sentences <- c(sentences, texts[["methods_claim_uncorrected"]])
    # The settings in the Model tab's words: its label, and the chosen value's words where the tab has them.
    gui <- integrationGuiTexts()
    by_status <- function(status) {
        hits <- Filter(\(parameter) identical(s(parameter$status), status), analysis$parameters)
        names <- vapply(hits, \(parameter) as.character(s(parameter$name)), character(1))
        names <- names[!names %in% c("sample_match", "sample_match_table") & !vapply(names, \(name) all(is.na(p(name))), logical(1))]
        vapply(names, function(name) {
            value <- p(name)
            words <- if (is.character(value) && length(value) == 1L) integrationParameterText(gui, "choice", name, value) else
                if (is.logical(value)) (if (isTRUE(value)) texts[["yes"]] else texts[["no"]]) else paste(format(value), collapse = ", ")
            sprintf("%s (%s)", integrationParameterText(gui, "param", name), words)
        }, character(1), USE.NAMES = FALSE)
    }
    provisional <- by_status("provisional_default")
    if (length(provisional)) sentences <- c(sentences, sprintf(texts[["methods_provisional"]], paste(provisional, collapse = "; ")))
    changed <- by_status("user_set")
    if (length(changed)) sentences <- c(sentences, sprintf(texts[["methods_user_set"]], paste(changed, collapse = "; ")))
    paste(sentences[nzchar(sentences)], collapse = " ")
}

#' The sentence for factors of which none was tested against the groups, from the record's status of each.
#' @param results The record's `results` block.
#' @return NULL where at least one factor was tested; else the sentence, with the reason where the status tells it
#'   (`not_tested`: the groups had been used to remove unwanted variation; `cannot_test`: too few groups or samples).
#' @noRd
integrationRecordUntested <- function(results, texts = integrationRecordTexts()) {
    table <- integrationRecordFrame(results$advisory_association %||% results$association)
    status <- if ("status" %in% names(table)) as.character(unlist(table$status)) else character()
    if ("tested" %in% status) return(NULL)
    texts[[if ("not_tested" %in% status) "methods_untested_groups_used" else
        if ("cannot_test" %in% status) "methods_untested_too_few" else "methods_untested"]]
}

# The choices of "remove before training" that take out the group means.
INTEGRATION_GROUP_REMOVALS <- c("group_means", "group_means_and_batch")

#' The short methods text of the Record tab (150 to 250 words), from the record alone; the full text
#' (`integrationMethodsText`) stays what the files hold.
#' @param record The record as read back from `analysis_record.json`.
#' @return One string, or NA without a complete integration.
#' @noRd
integrationMethodsShort <- function(record, texts = integrationRecordTexts()) {
    analysis <- integrationRecordAnalysisOf(record)
    block <- analysis$integration
    if (is.null(block) || !isTRUE(integrationRecordScalar(block$complete))) return(NA_character_)
    s <- integrationRecordScalar
    p <- function(name) integrationRecordParameter(analysis$parameters, name)
    number <- function(x) as.integer(s(x))
    used <- Filter(\(input) length(unlist(input$views_in_model)) > 0L, block$inputs)
    views <- lapply(used, \(input) unlist(input$views_in_model))
    omics <- vapply(used, \(input) as.character(s(input$omic)), character(1))
    named <- ifelse(lengths(views) > 1L, sprintf(texts[["short_input_many"]], omics, lengths(views)), omics)
    # The values each omic gave the model, omics with the same said once (`integrationRecordValuesKey`).
    values <- vapply(used, function(input) switch(integrationRecordValuesKey(input),
        values_corrected = texts[["short_values_corrected"]],
        values_uncorrected_available = texts[["short_values_uncorrected"]], texts[["short_values_normalised"]]), character(1))
    # Each pattern is one of the texts above, never a text already filled: a per cent sign in a name stays a name's.
    said <- vapply(unique(values), function(value) sprintf(value,
        paste(omics[values == value], collapse = ", ")), character(1))
    model <- block$model
    versions <- model$versions
    version <- function(x) { x <- s(x); if (is.na(x)) texts[["not_recorded"]] else sub(" .*$", "", as.character(x)) }
    m <- block$matching
    selection <- as.character(p("feature_selection"))
    removed <- as.character(p("remove_before_training"))
    trained <- unlist(model$seeds)
    samples <- nrow(integrationRecordFrame(m$samples))
    support <- model$support
    results <- block$results
    claim <- block$claim_limit
    limited <- isTRUE(as.logical(s(claim$applies)))
    untested <- if (!is.null(results)) integrationRecordUntested(results, texts)
    sentences <- c(
        if (isTRUE(as.logical(s(block$model_table_changed)))) texts[["methods_table_changed"]],
        sprintf(texts[["methods_inputs"]], sum(lengths(views)), length(used), paste(named, collapse = ", ")),
        unname(said),
        sprintf(texts[["short_software"]], version(versions$MOFA2), version(versions$R)),
        texts[[if (identical(s(m$rule), "user_table")) "short_matching_user" else "short_matching_saved"]],
        if (identical(p("technical_replicates"), "average")) texts[["short_replicates_average"]],
        if (length(removed) == 1L && removed %in% INTEGRATION_GROUP_REMOVALS) {
            sprintf(texts[["methods_remove_before_training"]], texts[[paste0("methods_remove_", removed)]])
        },
        if (selection %in% c("top_variance", "variance_above_trend")) {
            sprintf(texts[[paste0("short_selection_", selection)]], number(p("features_per_view")))
        } else texts[["short_selection_none"]],
        if (identical(p("scaling"), "feature_zscore")) texts[["short_scaled"]] else texts[["short_unscaled"]],
        sprintf(texts[["short_model"]], number(p("num_factors")), number(p("seed"))),
        sprintf(texts[[if (isTRUE(as.logical(s(model$converged)))) "short_settled" else "short_not_settled"]],
            number(model$iterations), number(model$factors_kept), samples, number(m$shared_samples)),
        if (length(trained) > 1L) sprintf(texts[["short_seeds"]], length(trained)),
        if (!is.null(support) && identical(as.logical(s(support$enabled)), FALSE)) {
            texts[["methods_support_off"]]
        } else if (!is.null(support) && isTRUE(number(support$refits) > 0L)) {
            unit <- as.character(s(support$unit))
            folds <- suppressWarnings(number(support$folds))
            sprintf(texts[["short_support"]], number(support$refits), if (!is.na(folds))
                sprintf(texts[[paste0("methods_support_fold_", unit)]], folds) else texts[[paste0("methods_support_", unit)]],
                sprintf("%.2f", as.numeric(s(support$min_median))), sprintf("%.2f", as.numeric(s(support$min_lowest))))
        },
        # A claim limit says by itself that no test is reported, and why.
        if (limited) {
            sprintf(texts[["short_claim_limit"]], paste(unlist(claim$group_corrected), collapse = ", "))
        } else if (!is.null(untested)) {
            untested
        } else if (!is.null(results)) {
            test <- as.character(integrationRecordParameter(results$parameters, "association_test"))
            adjust <- as.character(integrationRecordParameter(results$parameters, "p_adjust_method"))
            key <- if (identical(test, "permutation")) "short_test_permutation" else
                if (identical(test, "kruskal_wallis")) "short_test_kruskal" else "short_test_anova"
            sprintf(texts[["short_association"]], texts[[key]],
                integrationTextOr(integrationGuiTexts(), paste0("padjust_", adjust), adjust))
        },
        if (!is.null(results) && !is.null(integrationRecordPairingFacts(results))) texts[["short_pairing"]],
        if (length(integrationMethodsEnrichment(block, texts))) texts[["short_enrichment"]],
        if (!limited && !any(removed %in% INTEGRATION_GROUP_REMOVALS)) texts[["methods_claim_none"]],
        if (isTRUE(as.logical(s(claim$uncorrected)))) texts[["short_uncorrected"]],
        texts[["short_rest"]])
    paste(sentences[nzchar(sentences)], collapse = " ")
}

#' What the pairing (declared batch) association test did, from the record's results (VAL-1206 APP-02).
#' @param results The record's `results` block.
#' @return NULL when the test did not run (no table, or no factor tested); else `list(arrangements, floor, adjusted_over, named)`
#'   as text/numbers for the sentence and the settings rows.
#' @noRd
integrationRecordPairingFacts <- function(results) {
    table <- integrationRecordFrame(results$pairing_association)
    if (!nrow(table) || !"status" %in% names(table)) return(NULL)
    done <- table[table$status %in% "tested", , drop = FALSE]
    if (!nrow(done) || is.na(done$permutations[[1L]])) return(NULL)
    list(arrangements = format(round(as.numeric(done$permutations[[1L]])), big.mark = ",", scientific = FALSE, trim = TRUE),
        floor = format(signif(as.numeric(done$p_floor[[1L]]), 3L), scientific = FALSE, trim = TRUE),
        adjusted_over = as.integer(done$adjusted_over[[1L]]),
        # IR-03: the sentence on the within-media share and the naming rule needs the record to carry the share and the mark.
        # IR-10: "none" is said only when the table holds every tested factor (a table cut by "Factors shown" may lack the named row).
        named = if (nrow(done) >= as.integer(done$adjusted_over[[1L]]) &&
            all(c("within_share_adjusted_percent", "named") %in% names(done)) && any(!is.na(done$within_share_adjusted_percent))) {
            hit <- as.character(done$factor[as.logical(done$named) %in% TRUE])
            if (length(hit)) hit[[1L]] else "none"
        })
}

#' The facts of the report's Limitations section (KIT-239, INT-28), from the record only: the matched samples and the
#' runs averaged (`integrationLimitationFacts`), and the databases with the releases the analysis's enrichment used, read
#' from the record's enrichment table (`integrationRecordEnrichmentTables`; its columns by their headers, its rows of
#' the external databases STRING, KEGG and Reactome; none gives `character()`, and enrichment entries of which none is
#' readable give NULL, the services not known).
#' @param record An analysis record of an integration store (built or read from JSON).
#' @return `integrationLimitationFacts()`'s value; NULL without a complete integration block.
#' @noRd
integrationRecordLimitationFacts <- function(record, texts = integrationRecordTexts()) {
    block <- integrationRecordAnalysisOf(record)$integration
    if (is.null(block) || !isTRUE(integrationRecordScalar(block$complete))) return(NULL)
    m <- block$matching
    summary <- integrationRecordEnrichmentTables(block, texts)$summary
    external <- summary[[texts[["col_enrich_database"]]]] %in% c("STRING", "KEGG", "Reactome")
    services <- unique(as.character(summary[[texts[["col_enrich_release"]]]][external]))
    # AUDIT-KIT-239-impl I06: entries recorded but none readable: the services are not known (not "none was run").
    if (!length(services) && length(block$enrichment)) services <- NULL
    integrationLimitationFacts(m$samples, m$shared_samples, as.character(integrationRecordFrame(m$view_summary)$view),
        m$missing_samples, services)
}

#' The methods paragraph's sentences on the further figures (KIT-152; audits SCI-15 to SCI-17), from the record: how the
#' top features are ranked and what their lists claim; which values the scatter and heatmap show; each map drawn with
#' its software and settings, then the caution (and the group-correction sentence where the claim limit applies). A map
#' not drawn is not mentioned; results saved before KIT-152 give none.
#' @param outputs The record's `results$outputs`.
#' @param claim The record's `claim_limit`.
#' @return A character vector.
#' @noRd
integrationMethodsOutputs <- function(outputs, claim, texts = integrationRecordTexts()) {
    if (is.null(outputs)) return(character())
    s <- integrationRecordScalar
    heatmap <- as.character(s(outputs$heatmap_scaling))
    sentences <- c(sprintf(texts[["methods_top_features"]], as.integer(s(outputs$top_features))),
        sprintf(texts[["methods_feature_values"]], integrationRecordScaleText(outputs, texts)),
        integrationTextOr(texts, paste0("methods_heatmap_", heatmap), ""))
    maps <- outputs$maps %||% list()
    for (method in intersect(c("umap", "tsne"), names(maps))) {
        m <- maps[[method]]
        sentences <- c(sentences, if (method == "umap") sprintf(texts[["methods_umap"]], as.integer(s(m$factors)), s(m$version),
            as.integer(s(m$n_neighbors)), format(s(m$min_dist)), as.integer(s(m$n_epochs)), s(m$init), as.integer(s(m$seed))) else
            sprintf(texts[["methods_tsne"]], as.integer(s(m$factors)), s(m$version), format(s(m$perplexity)),
                as.integer(s(m$max_iter)), as.integer(s(m$seed))))
    }
    if (length(maps)) {
        sentences <- c(sentences, sprintf(texts[["methods_maps_caution"]], as.integer(s(maps[[1L]]$samples))),
            unname(texts[paste0("methods_maps_", intersect(c("umap", "tsne"), names(maps)))]))
        corrected <- as.character(unlist(claim$group_corrected))
        if (isTRUE(as.logical(s(claim$applies))) && length(corrected)) {
            sentences <- c(sentences, sprintf(texts[["methods_maps_group_corrected"]], paste(corrected, collapse = ", ")))
        }
    }
    sentences
}

#' The integration's study parameters (KIT-142), in the form of the omics' `study_parameters.txt`: one section per
#' table of `integrationRecordTables()` with "* item: value" lines, then the methods paragraph.
#' @param record An analysis record of an integration store.
#' @return A character vector (the file's lines).
#' @noRd
integrationStudyParameterLines <- function(record, texts = integrationRecordTexts()) {
    tables <- integrationRecordTables(record, texts)
    if (!length(tables)) return(character())
    section <- function(heading, lines) c(heading, strrep("-", nchar(heading)), lines, "")
    # VAL-1206 APP-05 (IR-06): a field without a value (the factor's strength of a STRING entry, the settings of a figure that has
    # none) is left out of its line, not printed as "Name: " with nothing after it.
    rows <- function(table) if (!nrow(table)) sprintf("* %s", texts[["none_recorded"]]) else
        vapply(seq_len(nrow(table)), function(i) {
            values <- unlist(table[i, ], use.names = FALSE)
            # Only the two fields named by the audit (an empty strength of the factor, an empty figure's settings) are left out.
            blank <- names(table) %in% unname(texts[c("col_enrich_strength", "col_settings")]) & !is.na(values) &
                !nzchar(trimws(as.character(values)))
            filled <- !blank
            paste0("* ", paste(sprintf("%s: %s", names(table)[filled], values[filled]), collapse = "; "))
        }, character(1))
    pairs <- function(table) sprintf("* %s: %s", table[[1L]], table[[2L]])
    # KIT-141: an enrichment sheet without an enrichment holds one row saying so.
    enriched <- function(table) if (identical(as.character(table[[1L]]), unname(texts[["none_recorded"]])))
        sprintf("* %s", texts[["none_recorded"]]) else rows(table)
    c(section(texts[["report_title"]], texts[["report_intro"]]),
        section(texts[["section_inputs"]], rows(tables$integration_inputs)),
        section(texts[["section_matching"]], pairs(tables$integration_matching)),
        section(texts[["section_settings"]], rows(tables$integration_settings)),
        section(texts[["section_model"]], pairs(tables$integration_model)),
        section(texts[["section_variance"]], pairs(tables$integration_variance)),
        section(texts[["section_results"]], rows(tables$integration_results)),
        # KIT-152: the further figures.
        section(texts[["section_outputs"]], rows(tables$integration_outputs)),
        # KIT-141: the enrichments and their terms.
        section(texts[["section_enrichment"]], enriched(tables$integration_enrichment)),
        section(texts[["section_enrichment_terms"]], enriched(tables$integration_enrichment_terms)),
        section(texts[["section_notes"]], if (nrow(tables$integration_notes)) sprintf("* %s", tables$integration_notes[[1L]]) else
            sprintf("* %s", texts[["none_recorded"]])),
        section(texts[["section_methods"]], c(texts[["methods_draft_note"]], "", integrationMethodsText(record, texts))))
}

#' Render the integration report (KIT-142) from a record file with the package's template
#' (`inst/reports/integration/integration_report.rmd`), in a temporary folder of its own.
#' @param record_path The record (`analysis_record.json`).
#' @param output_dir Where the report is written.
#' @param format `docx` (the omics' reports) or `html`.
#' @return The report's path.
#' @noRd
renderIntegrationReport <- function(record_path, output_dir, format = c("docx", "html")) {
    format <- match.arg(format)
    record_path <- normalizePath(record_path, winslash = "/", mustWork = TRUE)
    output_dir <- normalizePath(output_dir, winslash = "/", mustWork = TRUE)
    template <- system.file("reports", "integration", "integration_report.rmd", package = "MultiScholaR")
    if (!nzchar(template)) cli::cli_abort("the integration report template is not installed", class = "integration_report_missing")
    work <- tempfile("ir-")
    dir.create(work)
    on.exit(unlink(path.expand(as.character(work)), recursive = TRUE, expand = FALSE), add = TRUE)
    file.copy(template, work)
    rmarkdown::render(file.path(work, basename(template)), output_format = if (format == "docx") "word_document" else "html_document",
        output_file = paste0("integration_report.", format), output_dir = output_dir, intermediates_dir = work,
        params = list(record_path = record_path), envir = new.env(parent = globalenv()), quiet = TRUE)
}

#' The run behind each biological sample in each omic (KIT-348, E2), from the record's aligned sample table
#' (`<data set>_runs`, the runs of a sample joined by ";"): one row per omic, run and biological sample. It is the
#' effective match, whether it came from the saved names or from an uploaded table, so a run counted up differently in
#' one omic is seen as a different biological sample beside the others.
#' @param record An analysis record.
#' @return `data.frame(omic, run, biological_sample)`, no rows for a record without the model.
#' @noRd
integrationRecordRunMatch <- function(record) {
    block <- integrationRecordAnalysisOf(record)$integration
    empty <- data.frame(omic = character(), run = character(), biological_sample = character(), stringsAsFactors = FALSE)
    if (is.null(block) || !isTRUE(integrationRecordScalar(block$complete))) return(empty)
    samples <- integrationRecordFrame(block$matching$samples)
    rows <- lapply(block$inputs, function(input) {
        omic <- as.character(integrationRecordScalar(input$omic))
        do.call(rbind, c(list(empty), lapply(as.character(unlist(input$views_in_model)), function(view) {
            runs <- as.character(samples[[paste0(view, "_runs")]])
            runs[is.na(runs)] <- ""
            split <- strsplit(runs, ";", fixed = TRUE)
            data.frame(omic = omic, run = unlist(split), biological_sample = rep(as.character(samples$biological_sample), lengths(split)),
                stringsAsFactors = FALSE)
        })))
    })
    out <- do.call(rbind, c(list(empty), rows))
    out <- out[nzchar(out$run) & !duplicated(out), , drop = FALSE]
    rownames(out) <- NULL
    out
}

#' Save the integration's record and report into a folder (KIT-142): `analysis_record.json`, the record's workbook
#' (`analysis_record.xlsx`, with the integration sheets), `study_parameters.txt` and the rendered report; KIT-148: with
#' them the model file MOFA2 wrote (`model.hdf5`, the trained model without the training data; its SHA-256 is the
#' record's) and the run match (`sample_match.tsv`, KIT-348: every run in the model with its biological sample, `omic`,
#' `run`, `biological_sample`, whether from the saved names or from an uploaded table). When names outside ASCII were
#' handed to MOFA2 as stand-ins, `model_names.tsv` gives each stand-in's real name. Everything is
#' written in a short temporary folder and copied into `directory` with every file checked
#' (`withWorkflowShortFigureFolder`, KIT-052): a path too long for Windows, or a file the renderer did not write, stops
#' the save by name instead of losing the file silently.
#' @param manager The integration owner with an accepted model.
#' @param directory The folder (the project's study report folder).
#' @param format The report's format (`docx` or `html`).
#' @param renderFn `function(record_path, output_dir, format)` writing the report (`renderIntegrationReport`).
#' @param now The record's time.
#' @return `list(directory, files, methods, methods_short)`: the folder, the files written there, the methods paragraph
#'   the files hold, and the short one of the Record tab.
#' @noRd
integrationWriteRecordBundle <- function(manager, directory, format = "docx", renderFn = renderIntegrationReport, now = Sys.time(),
    table_changed = FALSE) {
    texts <- integrationRecordTexts()
    record <- buildWorkflowAnalysisRecord(manager, now)
    if (is.null(integrationRecordAnalysisOf(record))) {
        integrationGuiRefuse(texts[["record_no_model"]], "integration_record_no_model")
    }
    # Audit M3: the sample table was changed after this model was trained; the record, the report and the study parameters
    # say so (only then: otherwise the record is as before).
    if (isTRUE(table_changed)) record$analyses[[INTEGRATION_MODEL_OPERATION]]$integration$model_table_changed <- TRUE
    export <- manager$.context$snapshot$exports[[INTEGRATION_MODEL_OPERATION]]
    value <- withWorkflowStateScope(manager, function() hydrateSavedWorkflowEntity(manager$.context$store, export$reference)$value)
    match <- integrationRecordRunMatch(record)
    dir.create(directory, recursive = TRUE, showWarnings = FALSE)
    out <- withWorkflowShortFigureFolder(directory, function(scratch) {
        writeBin(integrationModelFileBytes(manager, value), file.path(scratch, "model.hdf5"))
        utils::write.table(match, file.path(scratch, "sample_match.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
        # model.hdf5 holds stand-ins for names outside ASCII; the table gives the real name of each.
        names_file <- if (!is.null(value$stand_in_names)) "model_names.tsv"
        if (!is.null(names_file)) {
            utils::write.table(stats::setNames(value$stand_in_names, c("kind", "name_in_model_file", "name")),
                file.path(scratch, names_file), sep = "\t", quote = FALSE, row.names = FALSE)
        }
        json <- file.path(scratch, "analysis_record.json")
        jsonlite::write_json(record, json, auto_unbox = TRUE, digits = I(17), null = "null", na = "null", pretty = TRUE)
        read <- jsonlite::read_json(json, simplifyVector = FALSE)
        writeWorkflowAnalysisRecordWorkbook(read, file.path(scratch, "analysis_record.xlsx"))
        writeLines(integrationStudyParameterLines(read, texts), file.path(scratch, "study_parameters.txt"), useBytes = TRUE)
        renderFn(json, scratch, format)
        expected <- c("analysis_record.json", "analysis_record.xlsx", "study_parameters.txt", paste0("integration_report.", format),
            "model.hdf5", "sample_match.tsv", names_file)
        checkWorkflowFigureFiles(file.path(scratch, expected), "the integration record or report was not written")
        list(files = expected, methods = integrationMethodsText(read, texts), methods_short = tryCatch(integrationMethodsShort(read, texts),
            # The short text is for the page only: without it the page shows the full one, and the save stands.
            error = function(error) NA_character_))
    }, message = "the integration record and report could not be copied into the project")
    # An earlier model's table of stand-in names would describe a model.hdf5 that is no longer there.
    if (is.null(value$stand_in_names)) unlink(path.expand(as.character(file.path(directory, "model_names.tsv"))), expand = FALSE)
    list(directory = directory, files = file.path(directory, out$files), methods = out$methods,
        methods_short = out$methods_short)
}

# ------------------------------------------------------------------------------------------------
# Replay (KIT-142 item 2): the record alone, with its inputs checked by checksum, gives the model again.
# ------------------------------------------------------------------------------------------------

#' Refuse a replay in plain words, classed `integration_replay_refused` and `integration_refused` with its own class.
#' @noRd
integrationReplayRefuse <- function(sentence, class) {
    integrationGuiRefuse(sentence, c(class, "integration_replay_refused"))
}

#' Compare the recorded software versions with this computer's (KIT-142): MOFA2, mofapy2, Python and R.
#' @param recorded The record's versions.
#' @param current This computer's (`integrationMofaVersions()`).
#' @return `data.frame(software, recorded, current, same)`.
#' @noRd
integrationReplayVersions <- function(recorded, current) {
    names <- c("MOFA2", "mofapy2", "python", "R")
    one <- function(x) { x <- integrationRecordScalar(x); if (is.na(x)) NA_character_ else sub(" .*$", "", as.character(x)) }
    out <- data.frame(software = names, recorded = vapply(names, \(n) one(recorded[[n]]), character(1)),
        current = vapply(names, \(n) one(current[[n]]), character(1)), stringsAsFactors = FALSE, row.names = NULL)
    out$same <- !is.na(out$recorded) & !is.na(out$current) & out$recorded == out$current
    out
}

#' Compare a replayed model with the recorded one numerically (KIT-142; INT-6 as corrected by INT-17, KIT-151: the
#' same inputs, settings and seed give the identical model on the same computer and software; on another processor
#' they usually agree to about 1e-12, the maths library pinned or not, but a factor near the detection limit can
#' differ, so a difference beyond `tolerance` on another computer is not by itself an error). Per table (factors, weights, variance explained per factor and in all, the sample table, the data set
#' summary): the largest absolute difference and the largest relative difference (largest absolute over the largest
#' absolute value of the recorded table). Tables of another shape, other labels or missing values in other places
#' differ outright (Inf).
#' @param recorded,replayed The model products as held outside their stores (`integrationModelComparable()`: the weights
#'   as one table; KIT-148).
#' @param tolerance The relative tolerance.
#' @return `list(tables, largest_relative, equal, identical)`.
#' @noRd
integrationCompareModels <- function(recorded, replayed, tolerance = 1e-5) {
    # KIT-349: a data set summary saved before a column was added is compared on the columns it recorded.
    columns <- names(recorded$view_summary)
    if (length(columns) && all(columns %in% names(replayed$view_summary))) {
        replayed$view_summary <- as.data.frame(replayed$view_summary)[columns]
    }
    # VAL-1206 (IR-01): the sample table gained `batch` (APP-01); one saved before is compared on the columns it recorded.
    columns <- names(recorded$samples)
    if (length(columns) && all(columns %in% names(replayed$samples))) {
        replayed$samples <- as.data.frame(replayed$samples)[columns]
    }
    tables <-do.call(rbind, lapply(c("factors", "weights", "variance_explained", "variance_total", "samples", "view_summary"),
        \(name) integrationCompareTable(name, recorded[[name]], replayed[[name]], tolerance)))
    list(tables = tables, largest_relative = max(tables$largest_relative), equal = all(tables$within_tolerance),
        identical = all(tables$identical))
}

#' Compare one recorded table with its repeat (KIT-142's rule, KIT-152 shared with the further figures): the largest
#' absolute and relative difference of the numeric columns; another shape, other labels or missing values in other
#' places differ outright (Inf).
#' @param name The table's name.
#' @param a,b The recorded and the repeated table.
#' @param tolerance The relative tolerance.
#' @return One row: `table, rows, largest_absolute, largest_relative, within_tolerance, identical`.
#' @noRd
integrationCompareTable <- function(name, a, b, tolerance = 1e-5) {
    a <- as.data.frame(a)
    b <- as.data.frame(b)
    same_shape <- identical(dim(a), dim(b)) && identical(names(a), names(b))
    numeric <- if (same_shape) names(a)[vapply(a, is.numeric, logical(1))] else character()
    labels_same <- same_shape && identical(a[setdiff(names(a), numeric)], b[setdiff(names(b), numeric)])
    x <- as.matrix(a[numeric])
    y <- as.matrix(b[numeric])
    na_same <- labels_same && identical(is.na(x), is.na(y))
    absolute <- if (na_same && length(x)) max(c(0, abs(x - y)), na.rm = TRUE) else if (na_same) 0 else Inf
    scale <- if (na_same && length(x)) max(c(0, abs(x)), na.rm = TRUE) else 0
    relative <- if (!is.finite(absolute)) Inf else if (absolute == 0) 0 else absolute / max(scale, .Machine$double.xmin)
    data.frame(table = name, rows = nrow(b), largest_absolute = absolute, largest_relative = relative,
        within_tolerance = relative <= tolerance, identical = identical(a, b), stringsAsFactors = FALSE)
}

#' Compare the further figures' recorded tables with those of the repeated analysis (KIT-152; ENG-15, ENG-22): the top
#' features' values (`top_feature_values`; the values given to the model, read from the store, so equal wherever the
#' model is) and each map's coordinates (`map_umap`, `map_tsne`). The maps' starts depend on the computer's numerical
#' libraries, so their coordinates are expected identical only on the same computer (`same_computer_only`).
#' @param recorded `integrationRecordedOutputs()`'s value.
#' @param results The repeated analysis's `integrationResults()`.
#' @param tolerance The relative tolerance.
#' @return `list(tables, equal, identical)`; `tables` with `same_computer_only`.
#' @noRd
integrationCompareOutputs <- function(recorded, results, tolerance = 1e-5) {
    names <- names(recorded)
    replayed <- lapply(stats::setNames(names, names), function(name) {
        if (identical(name, "feature_values")) return(results$feature_values)
        results$maps[[sub("^map_", "", name)]]$coordinates
    })
    # The columns compared as they are; a table read back from the store may carry other attributes.
    plain <- function(x) if (is.null(x)) data.frame() else data.frame(as.list(x), check.names = FALSE, stringsAsFactors = FALSE)
    # KIT-348 (A2): a project saved before KIT-348 is compared on the columns it recorded (the replay adds `views_missing`
    # to the maps), and without the display name, which KIT-348 changed for proteins (the feature id identifies the row).
    compared <- function(name) {
        old <- plain(recorded[[name]])
        new <- plain(replayed[[name]])
        if (ncol(old)) new <- new[names(old)[names(old) %in% names(new)]]
        drop <- function(x) x[setdiff(names(x), "display_name")]
        list(old = drop(old), new = drop(new))
    }
    tables <- do.call(rbind, lapply(names, function(name) {
        both <- compared(name)
        integrationCompareTable(if (name == "feature_values") "top_feature_values" else name, both$old, both$new, tolerance)
    }))
    tables$same_computer_only <- startsWith(names, "map_")
    list(tables = tables, equal = all(tables$within_tolerance), identical = all(tables$identical))
}

#' Repeat an integration analysis from its record (KIT-142). Before anything is trained, in plain words: every
#' recorded input must be found (at its recorded place, or where `manifests` says) with its recorded checksum
#' (`integration_replay_input_missing`, `integration_replay_input_changed`); MOFA2 and its Python must be available
#' (`integration_mofa_unavailable`). Software versions other than the recorded ones are a warning
#' (`integration_replay_versions_differ`), and the comparison is recorded. The inputs are imported into a new store under
#' `scratch`, the model trained with the recorded settings (the uploaded sample match included), the saved Results
#' settings applied, and the model compared with `recorded` when given.
#' @param record The analysis record (built, or read from JSON).
#' @param scratch A folder for the replay's store.
#' @param recorded The recorded model product as held outside its store (`integrationModelComparable()`), or NULL (no
#'   comparison).
#' @param manifests Named by omic: the input manifests' current paths (absent ones at their recorded place).
#' @param probe The MOFA2 capability probe.
#' @param trainer NULL for MOFA2, or a stand-in (tests).
#' @param current_versions This computer's versions; NULL takes `integrationMofaVersions()` when MOFA2 trains.
#' @param tolerance The relative tolerance of the comparison.
#' @param recorded_outputs The further figures' recorded tables (`integrationRecordedOutputs()`), or NULL (KIT-152).
#' @param recorded_enrichment KIT-141: the recorded enrichments read from the store (`integrationRecordedEnrichment()`),
#'   or NULL; each is repeated on the replayed model and compared (`integrationReplayEnrichment`).
#' @param enrichment_mode `recorded` (the recorded STRING answer and KEGG/Reactome tables; no network) or `query_again`.
#' @param enrichment_api_key The STRING key, for `query_again` only; never kept.
#' @param enrichment_query,enrichment_download The STRING client and the downloader (tests pass stand-ins).
#' @return `list(replayed, results, comparison, versions, parameters, outputs_comparison)`; `replayed` is the repeated
#'   model as held outside its store (`integrationModelComparable()`), since the replay's store is closed on return;
#'   `outputs_comparison` is `integrationCompareOutputs()`'s value when recorded outputs and saved Results settings are
#'   given; KIT-141: `enrichment_comparison` is `integrationReplayEnrichment()`'s value when recorded enrichments are given.
#' @noRd
replayIntegrationRecord <- function(record, scratch, recorded = NULL, manifests = NULL, probe = integrationMofaCapability,
    trainer = NULL, current_versions = NULL, tolerance = 1e-5, recorded_outputs = NULL, recorded_enrichment = NULL,
    enrichment_mode = "recorded", enrichment_api_key = NULL, enrichment_query = integrationStringRankedEnrichment,
    enrichment_download = integrationEnrichmentDownload) {
    texts <- integrationRecordTexts()
    analysis <- integrationRecordAnalysisOf(record)
    block <- analysis$integration
    if (is.null(analysis) || is.null(block) || !isTRUE(integrationRecordScalar(block$complete))) {
        integrationReplayRefuse(texts[["replay_no_model"]], "integration_replay_no_model")
    }
    s <- integrationRecordScalar
    paths <- character()
    for (input in block$inputs) {
        omic <- as.character(s(input$omic))
        path <- if (!is.null(manifests) && omic %in% names(manifests)) manifests[[omic]] else as.character(s(input$manifest_path))
        if (is.na(path) || !file.exists(path)) {
            integrationReplayRefuse(sprintf(texts[["replay_input_missing"]], omic, path), "integration_replay_input_missing")
        }
        if (!identical(digest::digest(file = path, algo = "sha256"), as.character(s(input$manifest_sha256)))) {
            integrationReplayRefuse(sprintf(texts[["replay_input_changed"]], omic), "integration_replay_input_changed")
        }
        paths[[omic]] <- path
    }
    if (is.null(trainer)) {
        capability <- probe()
        if (!isTRUE(capability$available)) {
            stop(structure(class = c("integration_mofa_unavailable", "integration_replay_refused", "integration_gui_refusal",
                "integration_refused", "error", "condition"), list(message = texts[["replay_mofa_unavailable"]], call = NULL,
                reason = capability$reason)))
        }
        current_versions <- current_versions %||% integrationMofaVersions()
    }
    versions <- NULL
    if (!is.null(current_versions)) {
        versions <- integrationReplayVersions(block$model$versions, current_versions)
        if (!all(versions$same)) {
            differ <- versions[!versions$same, , drop = FALSE]
            cli::cli_warn(sprintf(texts[["replay_versions_differ"]], paste(sprintf(texts[["replay_version_item"]], differ$software,
                ifelse(is.na(differ$recorded), texts[["not_recorded"]], differ$recorded),
                ifelse(is.na(differ$current), texts[["not_recorded"]], differ$current)), collapse = "; ")),
                class = "integration_replay_versions_differ")
        }
    }
    dir.create(scratch, recursive = TRUE, showWarnings = FALSE)
    manager <- newIntegrationStateOwner(tempfile("replay-", tmpdir = scratch))
    on.exit(closeWorkflowStateOwner(manager), add = TRUE)
    importIntegrationInputs(manager, dirname(unname(paths)), description = "Integration inputs imported (replay)")
    entry <- workflowOperationEntry(INTEGRATION_MODEL_OPERATION)
    parameters <- workflowReplayParameters(analysis$parameters, c(entry$parameters, "sample_match", "sample_match_table"))
    # KIT-349 (VAL-864; F2): a record saved before the check existed was not assessed; its replay is not assessed either.
    support_recorded <- !is.null(integrationRecordParameter(analysis$parameters, "support_check"))
    if (!support_recorded) parameters$support_check <- FALSE
    run <- runIntegrationModel(manager, parameters, probe = probe, trainer = trainer)
    results <- NULL
    if (!is.null(block$results)) {
        settings <- list()
        for (parameter in block$results$parameters) settings[[as.character(s(parameter$name))]] <- decodeWorkflowRecordValue(parameter$value)
        results <- integrationResults(run$value, integrationImportedObject(manager), settings, manager = manager)
    }
    # KIT-141: the recorded enrichments, repeated on the replayed model.
    enrichment_comparison <- if (length(recorded_enrichment)) integrationReplayEnrichment(manager, recorded_enrichment,
        enrichment_mode, enrichment_api_key, enrichment_query, enrichment_download, tolerance)
    enrichment_api_key <- NULL
    # KIT-148: read from the replay's store before it is closed.
    replayed <- integrationModelComparable(manager, run$value)
    # KIT-349 (VAL-853): a record saved before the RNA rule has no `min_expression`; its replay uses the new rule.
    notes <- if (is.null(integrationRecordParameter(analysis$parameters, "min_expression")) &&
        any(vapply(block$inputs, \(input) identical(as.character(s(input$omic)), "transcriptomics"), logical(1)))) {
        texts[["replay_min_expression_new_default"]]
    }
    if (!support_recorded) notes <- c(notes, texts[["replay_support_check_not_recorded"]])
    list(replayed = replayed, results = results, enrichment_comparison = enrichment_comparison, notes = notes,
        comparison = if (!is.null(recorded)) integrationCompareModels(recorded, replayed, tolerance),
        versions = versions, parameters = manager$.context$snapshot$exports[[INTEGRATION_MODEL_OPERATION]]$parameters,
        outputs_comparison = if (!is.null(recorded_outputs) && !is.null(results))
            integrationCompareOutputs(recorded_outputs, results, tolerance))
}

#' Reopen a saved integration project and repeat its analysis from its record (KIT-142): the project's store is
#' reopened, its record built and its latest model read, then `replayIntegrationRecord()` compares the repeated model
#' with it.
#' @param project_root The integration store's folder (the one holding `.workflow-entities`).
#' @param scratch A folder for the replay's store.
#' @param ... Passed to `replayIntegrationRecord()`.
#' @return `replayIntegrationRecord()`'s value with the record (`record`).
#' @noRd
replayIntegrationProject <- function(project_root, scratch, ...) {
    identity <- readSavedStoreIdentity(file.path(project_root, ".workflow-entities", "store.json"))
    manager <- newWorkflowStateOwner(newWorkflowEntityStore(project_root, identity$project_id, identity$workflow_id), reopen = TRUE)
    opened <- TRUE
    on.exit(if (opened) closeWorkflowStateOwner(manager), add = TRUE)
    record <- buildWorkflowAnalysisRecord(manager)
    export <- manager$.context$snapshot$exports[[INTEGRATION_MODEL_OPERATION]]
    # KIT-148: the recorded model read from its store before the store is closed.
    recorded <- if (!is.null(export)) integrationModelComparable(manager, withWorkflowStateScope(manager, function()
        hydrateSavedWorkflowEntity(manager$.context$store, export$reference)$value))
    # KIT-152: the further figures' recorded tables, read before the store is closed.
    recorded_outputs <- integrationRecordedOutputs(manager)
    # KIT-141: the recorded enrichments (products, rankings, STRING answers, KEGG/Reactome tables), read likewise.
    recorded_enrichment <- integrationRecordedEnrichment(manager)
    closeWorkflowStateOwner(manager)
    opened <- FALSE
    c(replayIntegrationRecord(record, scratch, recorded = recorded, recorded_outputs = recorded_outputs,
        recorded_enrichment = recorded_enrichment, ...), list(record = record))
}
