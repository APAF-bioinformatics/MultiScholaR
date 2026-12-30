# KIT-007: the operation registry behind the execution layer.

test_that("the registry carries the built-in operations with every fact the execution layer reads", {
    names <- workflowOperationNames()
    # KIT-031/032: the lipidomics and metabolomics declarations beside the proteomics operations (KIT-078: their compute steps on the `omics` role).
    expect_identical(names, c("DA-contrast-output", "da_publication", "enrichment", "integration_mofa_model", "lipid_between_sample_normalisation", "lipid_composite_figure", "lipid_da_contrast", "lipid_da_output", "lipid_da_publication", "lipid_da_tab_results", "lipid_duplicate_resolution", "lipid_filter_preview", "lipid_filtering_metrics", "lipid_final_pca", "lipid_integration_export", "lipid_intensity_filter",
        "lipid_itsd_normalisation", "lipid_log2", "lipid_norm_complete", "lipid_pearson_pairs", "lipid_pearson_selection",
        "lipid_qc_figures", "lipid_qc_finalize", "lipid_reset", "lipid_ruv", "lipid_ruv_diagnostics", "lipid_sample_removal", "lipid_session_export", "lipid_volcano_page", "metab_between_sample_normalisation", "metab_composite_figure", "metab_da_contrast", "metab_da_output", "metab_da_publication", "metab_da_tab_results", "metab_duplicate_resolution", "metab_filter_preview", "metab_filtering_metrics", "metab_final_pca", "metab_integration_export", "metab_intensity_filter",
        "metab_itsd_normalisation", "metab_log2", "metab_norm_complete", "metab_pearson_pairs", "metab_pearson_selection",
        "metab_qc_figures", "metab_qc_finalize", "metab_reset", "metab_ruv", "metab_ruv_diagnostics", "metab_sample_removal", "metab_session_export", "metab_volcano_page", "minimum_peptides_per_sample",
        "normalization-qc-figures", # KIT-122: the proteomics normalisation tab's QC figures as a worker product
        "normalization-ruv", "normalization-ruv-diagnostics", "normalization_filter_preview", "pearson-pairs", "pearson-selection",
        "pearson-skip", # KIT-248 (VAL-238 (ii), by file): the correlation Skip's in-process step
        "peptide_accession_cleanup", "peptide_imputation",
        "peptide_intensity_filter", "peptide_log2_matrix", "peptide_protein_evidence_filter", "peptide_qvalue_filter",
        "peptide_replicate_filter", "precursor_rollup", "protein_accession_cleanup", "protein_between_sample_normalisation",
        "protein_dpc_quant", "protein_duplicate_removal", "protein_intensity_filter", "protein_iq_rollup", "protein_peptide_count_filter",
        "protein_replicate_filter", "protein_ruv_covariates",
        # KIT-095: the transcriptomics declarations and publication operations.
        "trx_composite_figure", "trx_da_contrast", "trx_da_publication", "trx_da_tab_results", "trx_duplicate_resolution", "trx_expression_filter", "trx_filtering_metrics", "trx_final_pca", "trx_integration_export", "trx_qc_figures", "trx_qc_finalize", "trx_reset", "trx_ruv_diagnostics", "trx_ruv_grid", "trx_ruv_publication", "trx_ruviii_export", "trx_ruvs", "trx_sample_removal", "trx_session_export", "trx_tmm_logcpm", "trx_volcano_page", "wfx_fixture"))
    # KIT-010: the protein replicate filter as an operation on the row unit with the protein completion and publication.
    replicate <- workflowActionSpec("protein_replicate_filter")
    expect_identical(replicate$input, "checkpoint")
    expect_identical(replicate$input_class, "ProteinQuantitativeData")
    expect_identical(replicate$compute, "protein")
    expect_identical(replicate$completion, "protein")
    expect_identical(replicate$publication, "protein")
    expect_identical(replicate$variants, c("whole", "rows"))
    expect_identical(replicate$default_variant, "rows")
    expect_identical(replicate$declaration$unit, "row")
    expect_error(validateWorkflowProteinReplicateParameters(list(parallel_cores = 2L), list()), "required")
    expect_error(validateWorkflowProteinReplicateParameters(list(grouping_variable = "group", parallel_cores = 0), list()), "cores")
    expect_null(validateWorkflowProteinReplicateParameters(list(grouping_variable = "group"), list()))
    # KIT-009: the imputation step as an operation on the feature-group unit.
    imputation <- workflowActionSpec("peptide_imputation")
    expect_identical(imputation$step_label, "8_imputed")
    expect_identical(imputation$variants, c("grouped", "partitioned"))
    expect_identical(imputation$default_variant, "partitioned")
    expect_identical(imputation$declaration$unit, "feature_group")
    # KIT-049: the declared skip (default FALSE) beside the two imputation parameters, with a defaults mapping and a label.
    expect_identical(imputation$declaration$parameters, c("proportion_missing_values", "exclusion_column", "skip"))
    expect_identical(imputation$parameters, c("proportion_missing_values", "exclusion_column", "skip"))
    expect_identical(workflowOperationDefaults$peptide_imputation$skip, list(section = "peptideMissingValueImputation", key = "skip"))
    expect_identical(workflowParameterLabels$peptide_imputation$skip, "Skip imputation from technical replicates")
    expect_identical(workflowQualificationVariant(list(mode = "gui"), "peptide_imputation"), "partitioned")
    expect_error(validateWorkflowPeptideImputationParameters(list(proportion_missing_values = 1.5), list()), "proportion")
    expect_error(validateWorkflowPeptideImputationParameters(list(exclusion_column = "x"), list()), "required")
    expect_null(validateWorkflowPeptideImputationParameters(list(proportion_missing_values = 0.5, exclusion_column = NULL), list()))
    fixture <- workflowActionSpec("wfx_fixture")
    expect_true(fixture$diagnostic_only)
    expect_identical(fixture$compute, "fixture")
    expect_identical(fixture$handler, "computeWorkflowFixture")
    rollup <- workflowActionSpec("precursor_rollup")
    expect_identical(rollup$step_label, "4_precursor_rollup")
    expect_identical(rollup$variants, "p14")
    expect_identical(rollup$declaration$unit, "complete_sample")
    expect_identical(rollup$parameter_limit, 65536)
    filter <- workflowActionSpec("minimum_peptides_per_sample")
    expect_identical(filter$step_label, "6_sample_filtered")
    expect_identical(filter$parameter_limit, 262144)
    # KIT-008: the production variant an unqualified launch runs, in the worker and in process.
    expect_identical(filter$default_variant, "physical")
    expect_identical(rollup$default_variant, "p14")
    expect_null(fixture$default_variant)
    expect_identical(workflowQualificationVariant(list(mode = "gui"), "minimum_peptides_per_sample"), "physical")
    expect_identical(workflowQualificationVariant(list(mode = "gui"), "precursor_rollup"), "p14")
    expect_identical(filter$resolve, "resolveWorkflowSampleFilterParameters")
    expect_true(filter$inclusion_absence)
    for (name in names) if (!identical(workflowActionSpec(name)$compute, "in_process")) expect_true(exists(workflowActionSpec(name)$handler, mode = "function"), info = name)
    for (name in names) expect_true(exists(workflowActionSpec(name)$validate, mode = "function"))
})

test_that("unregistered or malformed operations refuse with the execution layer's class; entries are validated", {
    expect_error(workflowActionSpec("arbitrary_R_function"), class = "workflow_execution_unsupported")
    expect_error(workflowActionSpec(c("a", "b")), class = "workflow_execution_unsupported")
    expect_error(workflowActionSpec(NA_character_), class = "workflow_execution_unsupported")
    expect_error(validateWorkflowActionParameters("unregistered", list(), list()), class = "workflow_execution_unsupported")
    expect_error(workflowQualificationVariant(list(mode = "adapters", qualification = list(programme = "perf106-repair-v2",
        variant = "physical", member_sha256 = strrep("a", 64), deadline = 600)), "precursor_rollup"),
        class = "workflow_execution_invalid")
    expect_identical(workflowQualificationVariant(list(mode = "adapters", qualification = list(programme = "perf106-repair-v2",
        variant = "p14", member_sha256 = strrep("a", 64), deadline = 600)), "precursor_rollup"), "p14")
    entry <- workflowActionSpec("precursor_rollup")
    expect_error(registerWorkflowOperation(entry), class = "workflow_operation_invalid")
    broken <- entry
    broken$completion <- "lipid"
    expect_error(registerWorkflowOperation(broken, replace = TRUE), class = "workflow_operation_invalid")
    mismatched <- entry
    mismatched$name <- "renamed"
    expect_error(registerWorkflowOperation(mismatched), class = "workflow_operation_invalid")
    # A registered input class other than the record's refuses before any worker is dispatched.
    record <- list(class = "ProteinQuantitativeData", components = list(peptide_data = list(), design_matrix = list()),
        slots = list(sample_id = "Run", protein_id_column = "Protein", peptide_sequence_column = "Peptide"),
        dimensions = list(columns = c("Run", "Protein", "Peptide")))
    testthat::with_mocked_bindings(
        expect_error(validateWorkflowActionInput("precursor_rollup", NULL, list(state = "owned")), class = "workflow_execution_unsupported"),
        isSavedWorkflowReference = function(x) identical(x, "owned"), isDIAComponentCheckpoint = function(x) TRUE,
        readWorkflowStateMetadata = function(...) list(data = record)) # KIT-045: the execution layer calls the workflow name
    expect_identical(sort(workflowOperationNames()), sort(c("DA-contrast-output", "da_publication", "enrichment", "integration_mofa_model",
        "lipid_between_sample_normalisation", "lipid_composite_figure", "lipid_da_contrast", "lipid_da_output", "lipid_duplicate_resolution", "lipid_intensity_filter",
        "lipid_itsd_normalisation", "lipid_log2", "lipid_norm_complete", "lipid_pearson_pairs", "lipid_pearson_selection",
        "lipid_qc_finalize", "lipid_reset", "lipid_ruv", "lipid_ruv_diagnostics", "lipid_sample_removal", 
        "metab_between_sample_normalisation", "metab_composite_figure", "metab_da_contrast", "metab_da_output", "metab_duplicate_resolution", "metab_intensity_filter",
        "metab_itsd_normalisation", "metab_log2", "metab_norm_complete", "metab_pearson_pairs", "metab_pearson_selection",
        "metab_qc_finalize", "metab_reset", "metab_ruv", "metab_ruv_diagnostics", "metab_sample_removal", 
        "minimum_peptides_per_sample", "normalization-ruv", "normalization-ruv-diagnostics", "pearson-pairs", "pearson-selection", "peptide_imputation",
        "pearson-skip", # KIT-248 (VAL-238 (ii), by file)
        "peptide_intensity_filter", "peptide_protein_evidence_filter", "peptide_qvalue_filter", "peptide_replicate_filter",
        "precursor_rollup", "protein_accession_cleanup", "protein_duplicate_removal", "protein_intensity_filter",
        "protein_iq_rollup", "protein_replicate_filter", "wfx_fixture",
        "peptide_log2_matrix", "peptide_accession_cleanup", "protein_dpc_quant",
        "protein_between_sample_normalisation", "protein_peptide_count_filter", "protein_ruv_covariates",
        # KIT-078: what the omics figures and exports read from the matrix, in the worker.
        "lipid_qc_figures", "lipid_da_publication", "metab_qc_figures", "metab_da_publication",
        # KIT-082: what the tabs read from the whole matrix outside their steps.
        paste0(rep(c("lipid", "metab"), each = 6L), rep(c("_da_tab_results", "_filtering_metrics", "_final_pca", "_volcano_page", "_session_export", "_integration_export"), 2L)),
        # KIT-095: the transcriptomics declarations and publication operations.
        "trx_composite_figure", "trx_da_contrast", "trx_da_publication", "trx_da_tab_results", "trx_duplicate_resolution", "trx_expression_filter", "trx_filtering_metrics", "trx_final_pca", "trx_integration_export", "trx_qc_figures", "trx_qc_finalize", "trx_reset", "trx_ruv_diagnostics", "trx_ruv_grid", "trx_ruv_publication", "trx_ruviii_export", "trx_ruvs", "trx_sample_removal", "trx_session_export", "trx_tmm_logcpm", "trx_volcano_page",
        # KIT-122: what the proteomics normalisation tab's QC figures read from the matrix, in the worker.
        "normalization-qc-figures", "normalization_filter_preview", "lipid_filter_preview", "metab_filter_preview")))
})

test_that("a fresh R process resolves the same registry from the operation name alone", {
    skip_if_not_installed("callr")
    library_path <- .libPaths()
    root <- normalizePath(testthat::test_path("..", ".."))
    remote <- callr::r(function(root, library_path) {
        .libPaths(library_path)
        if (file.exists(file.path(root, "DESCRIPTION")) && requireNamespace("pkgload", quietly = TRUE))
            pkgload::load_all(root, quiet = TRUE) else library(MultiScholaR)
        ns <- asNamespace("MultiScholaR")
        lapply(get("workflowOperationNames", ns)(), function(name) {
            entry <- get("workflowActionSpec", ns)(name)
            entry[c("input", "input_class", "compute", "handler", "validate", "resolve", "parameter_limit",
                "completion", "publication", "step_label", "variants", "default_variant", "diagnostic_only")]
        })
    }, args = list(root = root, library_path = library_path))
    local <- lapply(workflowOperationNames(), function(name) workflowActionSpec(name)[c("input", "input_class", "compute",
        "handler", "validate", "resolve", "parameter_limit", "completion", "publication", "step_label", "variants",
        "default_variant", "diagnostic_only")])
    expect_identical(remote, local)
})

test_that("a worker request's publication context supplies the experiment paths the protein compute records (KIT-010 audit PE-03)", {
    request_dir <- withr::local_tempdir()
    expect_null(workflowRequestExperimentPaths(list(directory = request_dir)))
    expect_null(workflowRequestExperimentPaths(list()))
    saveRDS(list(experiment_label = "x", omic_type = "proteomics", experiment_paths = list(protein_qc_dir = "/p/protein_qc")),
        file.path(request_dir, "publication-context.rds"))
    expect_identical(workflowRequestExperimentPaths(list(directory = request_dir))$protein_qc_dir, "/p/protein_qc")
    saveRDS(list(proteomics = list(protein_qc_dir = "/q/protein_qc")), file.path(request_dir, "publication-context.rds"))
    expect_identical(workflowRequestExperimentPaths(list(directory = request_dir))$protein_qc_dir, "/q/protein_qc")
})

test_that("the DA publication is a registered worker operation with its own completion and publication roles (KIT-019)", {
    entry <- workflowActionSpec("da_publication")
    expect_identical(entry$input, "checkpoint")
    expect_identical(entry$input_class, "ProteinQuantitativeData")
    expect_identical(entry$compute, "protein")
    expect_identical(entry$completion, "da")
    expect_identical(entry$publication, "da")
    expect_identical(entry$parameters, "annotations")
    expect_null(entry$declaration)
    for (name in c(entry$handler, entry$validate)) expect_true(is.function(get(name, mode = "function")))
    expect_error(validateWorkflowDaPublicationParameters(list(other = 1), NULL), "annotations")
    expect_error(validateWorkflowDaPublicationParameters(list(annotations = "a-path"), NULL), "saved table reference")
    expect_null(validateWorkflowDaPublicationParameters(list(), NULL))
})

test_that("the enrichment declaration refuses worker dispatch (KIT-024); the normalisation tab's four and the differential analysis contrast run on the omics role (KIT-111 D11, KIT-112 D11)", {
    for (name in c("enrichment")) {
        entry <- workflowActionSpec(name)
        expect_identical(entry$compute, "in_process")
        expect_null(entry$handler)
        expect_identical(entry$completion, "in_process")
        expect_identical(entry$declaration$name, name)
        expect_error(assertWorkflowOperationDispatchable(name), class = "workflow_execution_unsupported")
    }
    # KIT-111 D11, a deliberate contract change: the four move to the managed worker's omics role with their handlers.
    handlers <- c(`normalization-ruv` = "computeWorkflowDiaNormalizationAction", `pearson-pairs` = "computeWorkflowDiaPearsonPairsAction",
        `pearson-selection` = "computeWorkflowDiaPearsonSelectionAction", protein_ruv_covariates = "computeWorkflowDiaRuvCovariatesAction",
        `DA-contrast-output` = "computeWorkflowDiaContrastAction")
    # KIT-112 D3: the differential analysis contrast takes a named input and, by the omics loop's rule, no `@args` section.
    expect_true(isTRUE(workflowActionSpec("DA-contrast-output")$named_input))
    expect_true("section" %in% names(workflowActionSpec("DA-contrast-output")))
    expect_null(workflowActionSpec("DA-contrast-output")$section)
    for (name in names(handlers)) {
        entry <- workflowActionSpec(name)
        expect_identical(entry[c("compute", "handler", "validate", "completion", "publication", "variants", "default_variant", "omic_type")],
            list(compute = "omics", handler = handlers[[name]], validate = "validateWorkflowOmicsParameters", completion = "omics",
                publication = "omics", variants = "whole", default_variant = "whole", omic_type = "proteomics"), info = name)
        expect_identical(entry$declaration$name, name)
        expect_identical(assertWorkflowOperationDispatchable(name)$compute, "omics", info = name)
    }
    expect_identical(assertWorkflowOperationDispatchable("protein_intensity_filter")$compute, "protein")
    # An in-process entry must carry its declaration and no handler; a worker entry must name a handler.
    expect_error(validateWorkflowOperationEntry(list(name = "x", input = "checkpoint", input_class = "ProteinQuantitativeData",
        compute = "in_process", handler = "h", validate = "validateWorkflowInProcessParameters", resolve = NULL,
        parameter_limit = 1, parameters = character(), completion = "in_process", publication = "in_process",
        omic_type = "proteomics", variants = "whole", diagnostic_only = FALSE, inclusion_absence = FALSE)),
        class = "workflow_operation_invalid")
})

test_that("a managed step hands the peptide QC completion context only to the peptide completion role (KIT-017)", {
    bus <- list(qc_params = list(peptide_qc = list(min_peptides = 2L)), filtering_progress = NULL)
    peptide <- workflowManagedCompletionContext("peptide_qvalue_filter", bus)
    expect_identical(peptide$peptide_qc, list(min_peptides = 2L))
    expect_null(workflowManagedCompletionContext("da_publication", bus))
    expect_null(workflowManagedCompletionContext("protein_accession_cleanup", bus))
})

test_that("a managed step that shows no plot at completion is acknowledged on its text alone (KIT-037)", {
    action <- list(reservation = list(id = "gui-one"), content_id = "content", expected_text = "[OK] Analysis Complete")
    ns <- function(id) paste0("da-", id)
    with_plot <- workflowManagedReadyPayload(ns, action, list(text = "status", plot = "grid", ack = "workflow_ack"))
    expect_identical(with_plot$plot_id, "da-grid")
    expect_identical(with_plot$text_id, "da-status")
    without <- workflowManagedReadyPayload(ns, action, list(text = "da_status", plot = NULL, ack = "workflow_ack"))
    expect_null(without$plot_id)
    expect_identical(without$expected_text, "[OK] Analysis Complete")
    expect_identical(without$input_id, "da-workflow_ack")
    # The DA module binds no plot to its managed step; the volcano identity stays an observation.
    body <- paste(deparse(da_server_run_analysis_handler), collapse = "\n")
    expect_match(body, "plot = NULL")
})

test_that("no registered DIA kernel draws random numbers; randomness would be a declared seed parameter (KIT-025)", {
    registerBuiltinWorkflowOperations()
    ns <- asNamespace("MultiScholaR")
    rng <- "\\b(set\\.seed|rnorm|runif|sample|sample\\.int|rbinom|rpois)\\s*\\("
    seen <- character()
    scan <- function(fn, name, depth) {
        if (depth > 4L || name %in% seen) return(character())
        seen <<- c(seen, name)
        text <- paste(deparse(fn), collapse = "\n")
        hits <- if (grepl(rng, text, perl = TRUE)) name else character()
        called <- unique(c(unlist(regmatches(text, gregexpr("[A-Za-z][A-Za-z0-9_.]*(?=\\()", text, perl = TRUE))),
            # do.call("name", ...) and do.call(name, ...) targets (KIT-025 audit PH-05)
            gsub("^do\\.call\\(\\s*[\"']?|[\"']?$", "", unlist(regmatches(text, gregexpr("do\\.call\\(\\s*[\"']?[A-Za-z][A-Za-z0-9_.]*[\"']?", text, perl = TRUE))))))
        for (callee in intersect(called, ls(ns))) {
            value <- get(callee, ns)
            if (is.function(value)) hits <- c(hits, scan(value, callee, depth + 1L))
        }
        hits
    }
    hits <- character()
    for (name in workflowOperationNames()) {
        entry <- workflowOperationEntry(name)
        if (!is.null(entry$handler)) hits <- c(hits, scan(get(entry$handler, ns), entry$handler, 1L))
        if (!is.null(entry$declaration$kernel)) hits <- c(hits, scan(entry$declaration$kernel, paste0(name, ":kernel"), 1L))
    }
    # KIT-095: the transcriptomics kernels reach KIT-093's count policy, whose text matches only in a message string
    # ("sample(s) with a zero library"); none of its calls draws a random number.
    parsed <- utils::getParseData(parse(text = deparse(validateTrxCounts), keep.source = TRUE))
    expect_false(any(parsed$token == "SYMBOL_FUNCTION_CALL" & parsed$text %in% c("set.seed", "rnorm", "runif", "sample", "sample.int", "rbinom", "rpois")))
    hits <- setdiff(hits, "validateTrxCounts")
    expect_identical(unique(hits), character(0))
    expect_gt(length(seen), 20L)
})

test_that("every registered worker step's section maps to its operation, and the in-process finishers name it (KIT-025 audit PH-02)", {
    registerBuiltinWorkflowOperations()
    # KIT-078: a recorded change to this rule. A worker step either maps to a section or its entry declares `section = NULL`
    # (the omics log2, between-sample, duplicate, Pearson and DA steps write no `@args` section; the publication steps commit nothing).
    declares_none <- function(name) {
        entry <- workflowOperationEntry(name)
        "section" %in% names(entry) && is.null(entry$section)
    }
    workers <- Filter(function(name) !identical(workflowOperationEntry(name)$compute, "in_process") && name != "wfx_fixture" &&
        name != "da_publication" && !declares_none(name), workflowOperationNames())
    for (prefix in c("lipid", "metab")) {
        expect_true(all(vapply(paste0(prefix, c("_log2", "_between_sample_normalisation", "_duplicate_resolution", "_pearson_pairs", "_pearson_selection",
            "_da_contrast", "_qc_figures", "_composite_figure", "_da_publication", "_da_tab_results", "_filtering_metrics", "_final_pca", "_volcano_page",
            "_session_export", "_integration_export")), declares_none, logical(1))), info = prefix)
        expect_false(any(vapply(paste0(prefix, c("_intensity_filter", "_itsd_normalisation", "_ruv")), declares_none, logical(1))), info = prefix)
    }
    # KIT-047/041: the DIA_LIMPA route's own sections (a section shared with the DIA route names the route's declaration);
    # the route's in-process declaration (the RUV covariates) is mapped too and is not a worker step.
    in_process <- Filter(function(name) identical(workflowOperationEntry(name)$compute, "in_process"), workflowOperationNames())
    expect_setequal(setdiff(unname(workflowAllSectionOperations()), in_process), workers)
    expect_true("protein_ruv_covariates" %in% unname(workflowAllSectionOperations()))
    expect_identical(workflowOperationForSection("rollUpPrecursorToPeptide"), "precursor_rollup")
    expect_identical(workflowOperationForSection("chooseBestProteinAccession"), "protein_accession_cleanup")
    expect_identical(workflowOperationForSection("chooseBestProteinAccession", "DIA"), "protein_accession_cleanup")
    expect_identical(workflowOperationForSection("chooseBestProteinAccession", "DIA_LIMPA"), "peptide_accession_cleanup")
    expect_identical(workflowOperationForSection("limpaDpcQuant", "DIA_LIMPA"), "protein_dpc_quant")
    expect_identical(workflowOperationForSection("log2TransformPeptideMatrix", "DIA_LIMPA"), "peptide_log2_matrix")
    expect_length(workflowOperationForSection("limpaDpcQuant"), 0L)
    expect_false(anyDuplicated(unname(workflowAllSectionOperations())) > 0L)
    expect_length(workflowOperationForSection("not a section"), 0L)
    expect_null(workflowOperationForSection(NULL))
})

test_that("every declared parameter has a reader's label and no label names an undeclared parameter (KIT-039)", {
    for (operation in workflowOperationNames()) {
        entry <- workflowOperationEntry(operation)
        labels <- workflowParameterLabels[[operation]] %||% list()
        expect_identical(setdiff(entry$parameters, names(labels)), character(), label = paste(operation, "unlabelled"))
        expect_identical(setdiff(names(labels) %||% character(), entry$parameters), character(), label = paste(operation, "undeclared label"))
        for (label in labels) expect_true(is.character(label) && length(label) == 1L && nzchar(label), label = operation)
    }
    expect_identical(setdiff(names(workflowParameterLabels), workflowOperationNames()), character())
})

test_that("every declared parameter of every registered operation has a defaults mapping (KIT-027)", {
    for (operation in workflowOperationNames()) {
        entry <- workflowOperationEntry(operation)
        unmapped <- setdiff(entry$parameters, c(names(entry$defaults), names(entry$declaration$fixed)))
        expect_identical(unmapped, character(), label = operation)
        for (mapping in entry$defaults) {
            expect_true(is.character(mapping) && mapping %in% c("fixed", "input", "no_shipped_default") ||
                is.list(mapping) && is.character(mapping$section) && is.character(mapping$key), label = operation)
        }
    }
})

test_that("a worker step may name its own deadline within the journey ceiling; none does since KIT-057 (the DPC step did under KIT-053)", {
  policy <- list(deadline = 1800L)
  # KIT-057 (user decision 2026-10-24): the DPC step runs on fastlimpadpc (168 s on the 300-sample corpus) and keeps
  # the policy's deadline; the entry it carried under KIT-053 (10,800 s for limpa) is gone.
  expect_null(workflowActionSpec("protein_dpc_quant")$worker_deadline)
  expect_identical(workflowActionWorkerDeadline("protein_dpc_quant", policy), 1800L)
  # Every registered worker step keeps the policy's deadline.
  others <- Filter(function(name) !identical(workflowActionSpec(name)$compute, "in_process"), workflowOperationNames())
  for (name in others) {
    expect_null(workflowActionSpec(name)$worker_deadline, info = name)
    expect_identical(workflowActionWorkerDeadline(name, policy), 1800L, info = name)
  }
  entry <- workflowActionSpec("protein_dpc_quant")
  for (bad in list(30L, 20000L, NA_integer_, "3600", c(600L, 900L))) {
    entry$worker_deadline <- bad
    expect_error(validateWorkflowOperationEntry(entry), class = "workflow_operation_invalid")
  }
  entry$worker_deadline <- 14400L
  expect_identical(validateWorkflowOperationEntry(entry)$worker_deadline, 14400L)
})

test_that("the RUV covariates step's ruv_mode is the tab's choice with no shipped default and a label (KIT-056)", {
  expect_identical(workflowOperationDefaults$protein_ruv_covariates$ruv_mode, "no_shipped_default")
  expect_true(nzchar(workflowParameterLabels$protein_ruv_covariates$ruv_mode))
  expect_true("ruv_mode" %in% workflowActionSpec("protein_ruv_covariates")$parameters)
})

test_that("KIT-111 F111-03, KIT-112 D11: only the normalisation tab's four and the differential analysis contrast take a named input that is not the head; every other operation keeps the head rule", {
    # KIT-122: and the normalisation tab's QC figures (a normalised state, a correlation result: not the head).
    named <- c("normalization-ruv", "pearson-pairs", "pearson-selection", "protein_ruv_covariates", "DA-contrast-output",
        "normalization-qc-figures")
    for (name in named) expect_true(isTRUE(workflowActionSpec(name)$named_input), info = name)
    for (name in c("protein_intensity_filter", "precursor_rollup", "lipid_pearson_pairs"))
        expect_null(workflowActionSpec(name)$named_input, info = name)
    head <- list(entity_id = "head", kind = "state")
    other <- list(entity_id = "normalised-final", kind = "state")
    testthat::with_mocked_bindings({
        for (name in named) {
            expect_invisible(assertWorkflowActionInputSelected(name, NULL, list(state = other)))
            expect_invisible(assertWorkflowActionInputSelected(name, NULL, list(state = head)))
        }
        expect_invisible(assertWorkflowActionInputSelected("protein_intensity_filter", NULL, list(state = head)))
        expect_error(assertWorkflowActionInputSelected("protein_intensity_filter", NULL, list(state = other)),
            "not the selected immutable checkpoint", class = "workflow_execution_stale")
    }, getWorkflowStateReference = function(manager) head, .package = "MultiScholaR")
    # A named-input flag must be a single logical.
    entry <- workflowActionSpec("pearson-pairs")
    entry$named_input <- "yes"
    expect_error(validateWorkflowOperationEntry(entry), class = "workflow_operation_invalid")
})
