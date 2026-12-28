# KIT-032: the metabolomics declarations, the KIT-031 twins (the step map `kit-001/step-map-metab.json`).
# KIT-073: built by the shared omics core (utils_workflow_omics_declarations.R) from the binding below: the class, the
# stored slots, the names and strings the metabolomics route records, and the adaptors that call the metabolomics
# kernels under the names the metab modules call them by (so the recorded `@args` keep their keys). The names below
# are the ones the modules, the record, the harness and the tests use.

metabolomicsOperationFields <- c("metabolite_data", "design_matrix")

#' The merge rules of a partitioned metabolomics declaration.
#' @noRd
metabolomicsPartitionMerge <- c(metabolite_data = "concatenate", design_matrix = "design")

metabRuvParameterNames <- omicsRuvParameterNames

#' The metabolomics binding of the omics declaration core.
#' @noRd
metabolomicsDeclarationBinding <- list(
    omic_type = "metabolomics", prefix = "metab", class = "MetaboliteAssayData", data_slot = "metabolite_data",
    id_slot = "metabolite_id_column", fields = metabolomicsOperationFields, merge = metabolomicsPartitionMerge,
    design_field = "design_matrix", feature_noun = "metabolite", long_table = "da_metabolites_long", design_input_prefix = "metab_assay_",
    significance_choice = TRUE,
    step_scope = "the step", da_scope = "the metabolomics DA",
    # KIT-217: the per-group count's two settings (values required per group, groups required) after today's two.
    intensity_parameters = c("metabolites_intensity_cutoff_percentile", "metabolites_proportion_of_samples_below_cutoff",
        "metabolites_min_values_per_group", "metabolites_min_groups"),
    intensity_threshold = "min_metabolite_intensity_threshold",
    step_labels = c(metab_intensity_filter = "2_Intensity_Filtered", metab_duplicate_resolution = "3_Duplicates_Resolved",
        metab_sample_removal = "3a_Samples_Removed",
        metab_qc_finalize = "4_QC_Complete", metab_itsd_normalisation = "5_ITSD_Normalised", metab_log2 = "6_Log2",
        metab_between_sample_normalisation = "7_Normalised", metab_ruv = "8_RUV_Corrected",
        metab_pearson_selection = "9_Correlation_Filtered", metab_norm_complete = "9_Normalisation_Complete",
        metab_reset = "0_Reset"),
    # KIT-094: the steps the shared core registers, runs, replays and records for this omic.
    steps = omicsRouteSteps,
    # KIT-078: the declarations on the worker's `omics` role.
    worker_steps = c("metab_intensity_filter", "metab_duplicate_resolution", "metab_sample_removal", "metab_itsd_normalisation", "metab_log2",
        "metab_between_sample_normalisation", "metab_ruv", "metab_pearson_pairs", "metab_pearson_selection", "metab_da_contrast"),
    # KIT-089: the intensity filter defaults to `partitioned` (user, 2026-11-06, on KIT-084's synthetic pairs: exact, peak
    # .77 and .81 of `whole`). KIT-100: log2 too (user, 2026-11-07, parity with proteomics: exact, peak .954 of `whole` in
    # KIT-084); duplicate resolution and every other step stay `whole`.
    default_variants = c(metab_intensity_filter = "partitioned", metab_log2 = "partitioned"),
    publications = omicsRoutePublications,
    # The worker's compute handler: the steps whose figures read the filtering metrics, the step whose product holds
    # native references, and the parameter naming a product the step depends on.
    filtering_steps = c("metab_intensity_filter", "metab_duplicate_resolution"),
    native_steps = "metab_da_contrast",
    dependency_parameters = "pairs",
    replay = omicsRouteReplay,
    record_outcomes = omicsRouteRecordOutcomes,
    # KIT-135: the declared integration input, written beside the integration object (`writeOmicsIntegrationInput`).
    integration_input = writeOmicsIntegrationInput,
    # The module calls the kernel by its own name, so the adaptor does too (the `@args` key `metaboliteIntensityFiltering`).
    filter_intensity = function(object, parameters) {
        metaboliteIntensityFiltering(object,
            metabolites_intensity_cutoff_percentile = parameters$metabolites_intensity_cutoff_percentile,
            metabolites_proportion_of_samples_below_cutoff = parameters$metabolites_proportion_of_samples_below_cutoff,
            metabolites_min_values_per_group = parameters$metabolites_min_values_per_group,
            metabolites_min_groups = parameters$metabolites_min_groups)
    },
    # As `resolveMetabDuplicateAssayData` runs it per assay; the module reads its per-assay statistics.
    resolve_duplicates = function(object) {
        resolved <- resolveMetabDuplicateAssayData(assayList = object@metabolite_data,
            metaboliteIdCol = object@metabolite_id_column, logWarnFn = function(...) NULL,
            designSamples = object@design_matrix[[object@sample_id]], annotationCol = object@annotation_id_column)
        object@metabolite_data <- resolved$resolvedAssayList
        list(object = object, value = list(stats = resolved$statsList))
    },
    optimise_ruv = function(object, mode, params) {
        runPerAssayRuvOptimizationFn <- runPerAssayRuvOptimization
        runPerAssayRuvOptimizationFn(theObject = object, ruv_mode = mode, params = params, experiment_paths = NULL)
    },
    extract_best_k = function(results) extractBestKPerAssay(results),
    extract_controls = function(results) extractCtrlPerAssay(results),
    filter_correlation = function(object, correlations, threshold) {
        filterSamplesByMetaboliteCorrelationThresholdFn <- filterSamplesByMetaboliteCorrelationThreshold
        filterSamplesByMetaboliteCorrelationThresholdFn(theObject = object, pearson_correlation_per_pair = correlations,
            min_pearson_correlation_threshold = threshold)
    },
    run_da = function(object, parameters) {
        runMetabolitesDAFn <- runMetabolitesDA
        runMetabolitesDAFn(theObject = object, contrasts_tbl = parameters$contrasts, formula_string = parameters$formula,
            da_q_val_thresh = parameters$qvalue, treat_lfc_cutoff = parameters$lfc, eBayes_trend = TRUE, eBayes_robust = TRUE,
            da_significance_method = daSignificanceMethod(parameters$significance_method))
    },
    # KIT-076: the kernel's halves and steps, for one declaration per contrast.
    da_preflight = function(object, contrasts, formula) {
        gone <- omicsDaGoneGroupsText(object@design_matrix, object@group_id, contrasts$contrasts)
        if (!is.null(gone)) stop(gone, call. = FALSE)
        assertOmicsDaDesignValues(object@design_matrix, formula,
            unlist(lapply(object@metabolite_data, names), use.names = FALSE), object@sample_id)
    },
    da_assay_input = function(...) prepareMetabDaAssayInput(...),
    da_fit = function(...) fitMetabDaAssayModel(...),
    da_apply = function(...) applyMetabDaContrasts(...),
    da_format = function(...) formatMetabDaContrastTable(...),
    da_count = function(...) countMetabDaSignificant(...),
    # KIT-079: the kernels' per-page and per-batch halves, for the partitioned variants.
    filter_intensity_page = function(page, threshold, proportion, id_column, sample_columns, group_labels = NULL,
        min_values_per_group = NULL, min_groups = NULL, protected_ids = NULL) metaboliteIntensityFilteringHelper(assay_table = page,
        min_metabolite_intensity_threshold = threshold, metabolites_proportion_of_samples_below_cutoff = proportion, metabolite_id_column = id_column,
        sample_columns = sample_columns, group_labels = group_labels, min_values_per_group = min_values_per_group,
        min_groups = min_groups, protected_ids = protected_ids),
    resolve_duplicates_batch = function(batch, id_column, sample_columns) resolveDuplicateFeaturesByIntensity(assay_tibble = batch,
        id_col = id_column, sample_cols = sample_columns),
    # As `resolveMetabDuplicateAssayData` reports each assay.
    duplicate_value = function(before, after, without_samples) list(stats = lapply(stats::setNames(names(before), names(before)), function(assay) {
        list(original = before[[assay]], resolved = after[[assay]], removed = if (without_samples[[assay]]) 0 else before[[assay]] - after[[assay]])
    })),
    # KIT-078: what the worker reads from the matrix for the step's figures and files.
    qc_dir_role = "metabolite_qc_dir",
    # KIT-327: with the RUV-corrected stage's images, each assay's figure of the factors against the design
    qc_plots = function(theObject, experiment_paths, stage, ...) {
        drawn <- generateMetabQcPlots(theObject = theObject, experiment_paths = experiment_paths, stage = stage, ...)
        writeOmicsRuvFactorsDesignFigures(theObject, experiment_paths$metabolite_qc_dir, stage, "metabolomics")
        drawn
    },
    composite_figure = function(qc_dir, output_dir, assay_names, ruv_mode) writeWorkflowOmicsNormComposite(qc_dir, assay_names, ruv_mode, "metabolomics",
        output_dir = output_dir),
    filtering_metrics = function(object) computeMetabFilteringMetrics(object),
    da_export = function(...) outputMetabDaResultsAllContrasts(...),
    # KIT-082: what the tabs show from the whole matrix.
    # D7 (KIT-105): metab's builder showed a failure in the plot; lipid's raised it for the worker to report.
    final_pca = function(object, color, shape) tryCatch(omicsNormFinalQcPcaPlot(object, color, shape), error = function(e) {
        ggplot2::ggplot() + ggplot2::annotate("text", x = 0.5, y = 0.5, label = paste("Error:", e$message), size = 4) + ggplot2::theme_void()
    }),
    volcano_widget = function(...) generateMetabDAVolcanoPlotGlimma(...)
)

metabolomicsStepLabels <- metabolomicsDeclarationBinding$step_labels

#' Unique feature ids per assay, by the id column when the table has it.
#' @noRd
metabolomicsFeatureCounts <- function(object) omicsFeatureCounts(metabolomicsDeclarationBinding, object)

#' The metabolomics state read for one action, and its metadata without a table (KIT-075).
#' @noRd
readMetabWorkflowState <- function(manager, reference = NULL) readWorkflowOmicsState(metabolomicsDeclarationBinding, manager, reference)

#' @noRd
readMetabWorkflowMetadata <- function(manager, reference = NULL) readWorkflowOmicsMetadata(metabolomicsDeclarationBinding, manager, reference)

#' The state without its matrix, and with only the id column (KIT-082).
#' @noRd
readMetabWorkflowShell <- function(manager, reference = NULL, measures = character()) readWorkflowOmicsShell(metabolomicsDeclarationBinding, manager, reference, measures)

#' @noRd
readMetabWorkflowIds <- function(manager, reference = NULL) readWorkflowOmicsIds(metabolomicsDeclarationBinding, manager, reference)

#' Identify the metabolomics DA manifest.
#' @noRd
isMetabResultManifest <- function(value) {
    is.list(value) && isTRUE(value[["schema", exact = TRUE]] %in% c("metab.da_results.v1", "metab.da_results.v2"))
}

#' Every metabolomics declaration, by name.
#' @noRd
metabolomicsWorkflowOperations <- function() omicsWorkflowOperations(metabolomicsDeclarationBinding)

metabIntensityFilterOperation <- function() omicsIntensityFilterOperation(metabolomicsDeclarationBinding)
metabDuplicateResolutionOperation <- function() omicsDuplicateResolutionOperation(metabolomicsDeclarationBinding)
metabQcFinalizeOperation <- function() omicsStoreOperation(metabolomicsDeclarationBinding, "metab_qc_finalize")
metabNormCompleteOperation <- function() omicsStoreOperation(metabolomicsDeclarationBinding, "metab_norm_complete")
metabResetOperation <- function() omicsStoreOperation(metabolomicsDeclarationBinding, "metab_reset")
metabItsdNormalisationOperation <- function() omicsItsdNormalisationOperation(metabolomicsDeclarationBinding)
metabLog2Operation <- function() omicsLog2Operation(metabolomicsDeclarationBinding)
metabBetweenSampleNormalisationOperation <- function() omicsBetweenSampleNormalisationOperation(metabolomicsDeclarationBinding)
metabRuvOperation <- function() omicsRuvOperation(metabolomicsDeclarationBinding)
metabPearsonPairsOperation <- function() omicsPearsonPairsOperation(metabolomicsDeclarationBinding)
metabPearsonSelectionOperation <- function() omicsPearsonSelectionOperation(metabolomicsDeclarationBinding)
metabDaOperation <- function() omicsDaOperation(metabolomicsDeclarationBinding)
metabDaContrastOperation <- function() omicsDaContrastOperation(metabolomicsDeclarationBinding)

# The metabolomics names of the wrappers (KIT-032), one body each in the core.

#' @noRd
runMetabReferenceIntensityFilter <- function(manager, percentile, proportion, config, description = NULL, state_name = NULL,
    hydrate = FALSE, protected_features = NULL) {
    runWorkflowOmicsReferenceIntensityFilter(metabolomicsDeclarationBinding, manager, percentile, proportion, config, description,
        state_name, hydrate, protected_features = protected_features)
}

#' @noRd
runMetabReferenceDuplicateResolution <- function(manager, config, description = NULL, state_name = NULL, hydrate = FALSE) {
    runWorkflowOmicsReferenceDuplicateResolution(metabolomicsDeclarationBinding, manager, config, description, state_name, hydrate)
}

#' @noRd
runMetabReferenceItsdNormalisation <- function(manager, aggregation, feature_ids, config, description = NULL, state_name = NULL,
    hydrate = FALSE) {
    runWorkflowOmicsReferenceItsdNormalisation(metabolomicsDeclarationBinding, manager, aggregation, feature_ids, config,
        description, state_name, hydrate)
}

#' @noRd
runMetabReferenceLog2 <- function(manager, offset, config, description = NULL, state_name = NULL, hydrate = FALSE) {
    runWorkflowOmicsReferenceLog2(metabolomicsDeclarationBinding, manager, offset, config, description, state_name, hydrate)
}

#' @noRd
runMetabReferenceBetweenSampleNormalisation <- function(manager, method, config, description = NULL, state_name = NULL,
    hydrate = FALSE) {
    runWorkflowOmicsReferenceBetweenSampleNormalisation(metabolomicsDeclarationBinding, manager, method, config, description,
        state_name, hydrate)
}

#' @noRd
runMetabReferenceRuv <- function(manager, parameters, config, description = NULL, state_name = NULL, hydrate = FALSE) {
    runWorkflowOmicsReferenceRuv(metabolomicsDeclarationBinding, manager, parameters, config, description, state_name, hydrate)
}

#' @noRd
runMetabReferenceCorrelation <- function(manager, group, threshold, config, description = NULL, state_name = NULL,
    hydrate = FALSE) {
    runWorkflowOmicsReferenceCorrelation(metabolomicsDeclarationBinding, manager, group, threshold, config, description,
        state_name, hydrate)
}

#' @noRd
recordMetabDesignProvenance <- function(manager, object, source_dir = NULL, design_file = NULL) {
    recordWorkflowOmicsDesignProvenance(metabolomicsDeclarationBinding, manager, object, source_dir, design_file)
}

#' The design state's object (KIT-103 C7): the `MetaboliteAssayData` of a builder result or an imported
#' design, with today's argument mapping (the builder commit and the import, each at 70af7bb4): the
#' mapping's id column, its annotation and internal-standard pattern when set (else NA), the
#' `Run`, `group` and `tech_rep_group` roles and the configuration as `args`. The shape of a
#' configuration's `design$build_object(results, columnMapping)`.
#' @param results A list with `data_cln`, `design_matrix` (with `tech_rep_group`) and `config_list`.
#' @param columnMapping The column mapping.
#' @noRd
metabDesignObject <- function(results, columnMapping) {
    annotation <- columnMapping$annotation_col
    if (is.null(annotation) || is.na(annotation) || !nzchar(annotation)) annotation <- NA_character_
    pattern <- columnMapping$is_pattern
    if (is.null(pattern) || is.na(pattern)) pattern <- NA_character_
    args <- results$config_list
    # KIT-326: the import's own internal-standard flag column (a MetaboLights MAF table's `is_internal_standard`), when it
    # declared one; the normalisation uses it before any pattern.
    flag <- columnMapping$is_flag_col
    if (is.character(flag) && length(flag) == 1L && !is.na(flag) && nzchar(flag)) args$internal_standard_flag_column <- flag
    # The design save keeps only the id, annotation and sample columns, so the import resolved the flagged ids per assay.
    if (is.list(columnMapping$is_flag_ids) && length(columnMapping$is_flag_ids)) args$internal_standard_ids <- columnMapping$is_flag_ids
    # KIT-326 (VAL-754): the import's negative-intensity handling travels with the object, into the record's design step.
    if (is.character(columnMapping$negative_handling)) args$negative_handling <- columnMapping$negative_handling
    createMetaboliteAssayData(metabolite_data = results$data_cln, design_matrix = results$design_matrix,
        metabolite_id_column = columnMapping$metabolite_id_col,
        annotation_id_column = annotation, sample_id = "Run", group_id = "group",
        technical_replicate_id = "tech_rep_group", database_identifier_type = "Unknown",
        internal_standard_regex = pattern, args = args)
}

#' @noRd
runMetabReferenceDaAnalysis <- function(manager, source, settings, contrasts) {
    runWorkflowOmicsReferenceDaAnalysis(metabolomicsDeclarationBinding, manager, source, settings, contrasts)
}

#' @noRd
replayMetabolomicsStep <- function(manager, step, parameters) {
    replayWorkflowOmicsStep(metabolomicsDeclarationBinding, manager, step, parameters)
}
