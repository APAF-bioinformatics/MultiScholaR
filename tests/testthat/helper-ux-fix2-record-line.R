# What test-ux-fix2-record-line*.R share: each of those files runs in its own process, side by side.
# The record, its report and the integration input describe the steps that led to the table that was analysed. A Reset of
# lipidomics, metabolomics or transcriptomics keeps the steps it undid in the history; each case runs one set of settings,
# Reset (or runs again directly), the second set, and compares with a new project that ran the second set only.

lineQuiet <- function(expr) {
    value <- NULL
    utils::capture.output(value <- suppressWarnings(suppressMessages(expr)))
    value
}

lineBorrow <- function(files) {
    env <- new.env(parent = parent.frame())
    for (file in files) {
        for (e in parse(testthat::test_path(file))) {
            if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, env)
        }
    }
    env
}
lineSettings <- function(ruv = TRUE, k = 1L, itsd = TRUE, correlation = TRUE, declared = FALSE) {
    list(ruv = ruv, k = k, itsd = itsd, correlation = correlation, declared = declared)
}

lineQc <- function(fixture, omic, prefix) {
    config <- fixture$workflow$config_list
    lineQuiet({
        if (identical(omic, "lipidomics")) {
            runLipidReferenceIntensityFilter(fixture$owner, 1, 0.5, config, hydrate = FALSE)
            runLipidReferenceDuplicateResolution(fixture$owner, config, hydrate = FALSE)
        } else {
            runMetabReferenceIntensityFilter(fixture$owner, 1, 0.5, config, hydrate = FALSE)
            runMetabReferenceDuplicateResolution(fixture$owner, config, hydrate = FALSE)
        }
        commitWorkflowOmicsStoreStep(fixture$owner, paste0(prefix, "_qc_finalize"), paste0(prefix, "_qc_complete"), config,
            "QC processing complete - ready for normalization")
    })
}

# A project after quality control.
lineProject <- function(omic, env = parent.frame()) {
    lipid <- identical(omic, "lipidomics")
    fixture <- (if (lipid) lipidDeclarationsOwner else metabDeclarationsOwner)(withr::local_tempdir(.local_envir = env))
    withr::defer(closeDIAStateAdapter(fixture$owner), envir = env)
    prefix <- if (lipid) "lipid" else "metab"
    lineQc(fixture, omic, prefix)
    c(fixture, list(omic = omic, prefix = prefix, start = getWorkflowStateReference(fixture$owner)))
}

lineStandards <- function(project) {
    lipid <- identical(project$omic, "lipidomics")
    lapply(methods::slot(project$object, if (lipid) "lipid_data" else "metabolite_data"), function(assay) {
        ids <- as.character(assay[[if (lipid) project$object@lipid_id_column else project$object@metabolite_id_column]])
        utils::head(grep("^IS_", ids, value = TRUE), 2L)
    })
}

# The normalisation the tab runs, then the differential analysis.
lineRun <- function(project, settings) {
    lipid <- identical(project$omic, "lipidomics")
    owner <- project$owner
    config <- project$workflow$config_list
    step <- function(name, ...) get(sprintf("run%sReference%s", if (lipid) "Lipid" else "Metab", name))(owner, ...)
    lineQuiet({
        if (!isFALSE(settings$itsd)) step("ItsdNormalisation", "median", if (identical(settings$itsd, "hand")) lineStandards(project),
            config, hydrate = FALSE)
        step("Log2", 1, config, hydrate = FALSE)
        step("BetweenSampleNormalisation", "cyclicloess", config, hydrate = FALSE)
        if (settings$ruv) {
            parameters <- (if (lipid) lipidDeclarationsRuvParameters else metabDeclarationsRuvParameters)()
            parameters$manual_k <- settings$k
            # A declared design, as the RUV panel sends it: its run records what the diagnostics "after" part reads.
            if (settings$declared) parameters <- list(ruv_design = "groups_all_features", ruv_grouping_variable = "group",
                ruv_k = settings$k, ruv_k_rule = "user", ruv_k_seed = 1L)
            step("Ruv", parameters, config, hydrate = FALSE)
        }
        if (settings$correlation) {
            step("Correlation", "group", 0.5, config, hydrate = FALSE)
        } else {
            complete <- paste0(project$prefix, "_norm_complete")
            commitWorkflowOmicsStoreStep(owner, complete, complete, config, "Normalisation complete (correlation filtering skipped)")
        }
        da <- step("DaAnalysis", getWorkflowStateReference(owner),
            list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0), project$workflow$contrasts_tbl)
    })
    as.data.frame(da$results[[if (lipid) "da_lipids_long" else "da_metabolites_long"]])
}

lineReset <- function(project) {
    testthat::local_mocked_bindings(showNotification = function(...) NULL, .package = "shiny")
    data <- omicNormReactiveState()
    shiny::isolate(data$post_filter_obj <- project$start)
    lineQuiet(shiny::isolate(resetOmicNorm(project$workflow, data, function(...) NULL, omicGuiConfig(project$omic))))
    expect_identical(project$owner$current_state, paste0(project$prefix, "_reset"), info = "reset precondition")
}

# Without ids and hashes, which differ between any two projects.
lineStrip <- function(value) {
    if (!is.list(value) || is.data.frame(value)) return(value)
    if (!is.null(names(value))) value <- value[!grepl("entity_id|sha256|_at$|^state$|seconds|elapsed", names(value))]
    lapply(value, lineStrip)
}

# A file or content hash differs between any two projects.
lineNoHashes <- function(value) {
    if (is.character(value)) return(sub("^[0-9a-f]{64}$", "<sha256>", value))
    if (!is.list(value)) return(value)
    value[] <- lapply(value, lineNoHashes)
    value
}

# By value: the matrix that entered RUV and every number of the diagnostics "after" part, and the integration input.
lineValues <- function(project) {
    owner <- project$owner
    binding <- if (identical(project$omic, "lipidomics")) lipidomicsDeclarationBinding else metabolomicsDeclarationBinding
    lineQuiet(withWorkflowStateScope(owner, function() {
        source <- ruvDiagnosticsRunState(owner, project$prefix)
        inputs <- if (!is.null(source)) omicsRuvDiagnosticsRunInputs(binding, owner, source)
        controls <- if (!is.null(inputs)) utils::head(rownames(inputs$assays[[1L]]$values), 6L)
        product <- if (!is.null(inputs)) buildRuvDiagnosticsProduct("after", "cheap", inputs, control_ids = controls,
            requested = FALSE, state = "state", deadline = NULL)
        integration <- omicsIntegrationInputSource(binding, owner)
        list(entered = lapply(inputs$assays, function(assay) assay$values), diagnostics = lineStrip(product),
            integration = lineStrip(integration))
    }))
}

# What the record says, without ids and times.
lineDescription <- function(owner, until = character()) {
    record <- buildWorkflowAnalysisRecord(owner)
    lineNoHashes(list(steps = lapply(record$steps, function(step) step[c("operation", "state", "variant", "step_label", "parameters",
            "outcomes", "preceded_by", "dimensions")]),
        inputs = lengths(lapply(record$steps, function(step) step$input_entity_ids)),
        ruv = workflowRuvDesignSummary(record), analyses = names(record$analyses),
        lineage = names(protIntegrationInputLineage(owner, until))))
}

lineCases <- list(
    "RUV, then without" = list(first = lineSettings(), second = lineSettings(ruv = FALSE)),
    "without RUV, then with" = list(first = lineSettings(ruv = FALSE), second = lineSettings()),
    "k = 1, then k = 2" = list(first = lineSettings(), second = lineSettings(k = 2L)),
    "internal standard, then none" = list(first = lineSettings(), second = lineSettings(itsd = FALSE)),
    "none, then internal standard" = list(first = lineSettings(itsd = FALSE, ruv = FALSE), second = lineSettings(ruv = FALSE)),
    "declared design: without RUV, then with" = list(first = lineSettings(ruv = FALSE), second = lineSettings(declared = TRUE)),
    "declared design: with RUV, then with another k" = list(first = lineSettings(declared = TRUE),
        second = lineSettings(k = 2L, declared = TRUE)),
    "internal standards picked by hand, then none" = list(first = lineSettings(itsd = "hand"), second = lineSettings(itsd = FALSE)),
    "correlation filter, then Skip" = list(first = lineSettings(), second = lineSettings(ruv = FALSE, correlation = FALSE)))

# Proteomics' and the diagnostics' own helpers.

# What the tab requests for the head: the automatic cheap part, then "Compute" (the shuffles).
lineCompute <- function(project) {
    owner <- project$owner
    stage <- if (ruvDiagnosticsBeforeApplies(owner, project$prefix)) "before" else "after"
    controls <- utils::head(as.character(lineStandardsIds(project)), 6L)
    operation <- paste0(project$prefix, "_ruv_diagnostics")
    seen <- list()
    for (part in c("cheap", "shuffle")) {
        lineQuiet(withWorkflowStateScope(owner, function() {
            display <- computeWorkflowOmicsRuvDiagnosticsAction(owner, list(operation = operation,
                parameters = list(stage = stage, part = part, requested = identical(part, "shuffle"), control_ids = controls,
                    offset = 0), input_references = list(state = getWorkflowStateReference(owner))), NULL)$display
            if (!is.null(display$message)) stop(display$message)
            acceptRuvDiagnosticsProduct(owner, display)
        }))
        seen[[part]] <- list(page = lineNoHashes(lineStrip(readRuvDiagnosticsOfHead(owner))),
            record = lineNoHashes(lineStrip(buildWorkflowAnalysisRecord(owner)$ruv_diagnostics)))
    }
    seen
}

# Feature names of the first assay that are not internal standards: the supplied control list.
lineStandardsIds <- function(project) {
    lipid <- identical(project$omic, "lipidomics")
    assay <- methods::slot(project$object, if (lipid) "lipid_data" else "metabolite_data")[[1L]]
    ids <- as.character(assay[[if (lipid) project$object@lipid_id_column else project$object@metabolite_id_column]])
    unique(grep("^IS_", ids, value = TRUE, invert = TRUE))
}

# Proteomics' integration input reads the lineage as far as the normalisation.
lineSame <- function(manager, fresh, until = c("normalized", "ruv_corrected")) {
    said <- lineDescription(manager, until)
    expected <- lineDescription(fresh, until)
    for (field in names(expected)) expect_identical(said[[field]], expected[[field]], info = field)
}
