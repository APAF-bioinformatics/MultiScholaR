# The record, its report and the integration input describe the steps that led to the table that was analysed. A Reset of
# lipidomics, metabolomics or transcriptomics keeps the steps it undid in the history; each case runs one set of settings,
# Reset (or runs again directly), the second set, and compares with a new project that ran the second set only.
library(testthat)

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
            commitWorkflowOmicsStoreStep(owner, complete, complete, config, "Normalization complete (correlation filtering skipped)")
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

for (omic in c("lipidomics", "metabolomics")) {
    for (case in names(lineCases)) {
        for (route in c("Reset", "run again")) {
            test_that(sprintf("%s: %s (%s): the record is that of the second run alone", omic, case, route), {
                skip_if_not(workflowOwnerCapable())
                settings <- lineCases[[case]]
                project <- lineProject(omic)
                lineRun(project, settings$first)
                if (identical(route, "Reset")) lineReset(project) else
                    lineQuiet(selectWorkflowStateReference(project$owner, paste0(project$prefix, "_qc_complete")))
                da <- lineRun(project, settings$second)
                fresh <- lineProject(project$omic)
                expected_da <- lineRun(fresh, settings$second)
                expect_identical(da, expected_da)
                said <- lineDescription(project$owner)
                expected <- lineDescription(fresh$owner)
                for (field in names(expected)) expect_identical(said[[field]], expected[[field]], info = field)
                said <- lineValues(project)
                expected <- lineValues(fresh)
                for (field in names(expected)) expect_equal(said[[field]], expected[[field]], info = field)
            })
        }
    }

    test_that(sprintf("%s: a Reset with nothing run again records no normalisation", omic), {
        skip_if_not(workflowOwnerCapable())
        project <- lineProject(omic)
        lineRun(project, lineSettings())
        lineReset(project)
        fresh <- lineProject(omic)
        operations <- function(owner) vapply(buildWorkflowAnalysisRecord(owner)$steps, function(step) step$operation, "")
        expect_identical(operations(project$owner), operations(fresh$owner))
    })
}

# ---- a session saved with the steps a Reset left behind, and its stored record ----------------------------------------

for (omic in c("lipidomics", "metabolomics")) {
    test_that(sprintf("%s: a saved session with undone RUV steps loads with the right record; an old record asks for Save", omic), {
        skip_if_not(workflowOwnerCapable())
        sessions <- lineBorrow(c("test-workflow-omics-sessions.R", "test-ux-fix2-omics-session.R"))
        case <- sessions$omicsSessionCase(omic)
        project <- lineProject(omic)
        lineRun(project, lineSettings())
        lineReset(project)
        lineRun(project, lineSettings(ruv = FALSE))
        project$workflow$design_matrix <- project$object@design_matrix
        project$workflow$qc_params <- list(min_pearson_correlation_threshold = 0.5)
        project$workflow[[case$counts_field]] <- list(n = 1L)
        lineQuiet(sessions$omicsSessionExport(case, project$workflow, project$source_dir))
        files <- list.files(project$source_dir, full.names = TRUE)
        files <- files[!dir.exists(files)]
        loaded <- lineQuiet(sessions$omicsParityLoad(case, files, withr::local_tempdir()))
        owner <- loaded$workflow$state_manager
        ran <- function(manager) vapply(buildWorkflowAnalysisRecord(manager)$steps, function(step) step$operation, "")
        expect_identical(ran(owner), ran(project$owner))
        expect_false(any(grepl("_ruv$|_reset$", ran(owner))))
        # The record an earlier version stored names the undone step: Copy and Report then ask for Save again.
        folder <- withr::local_tempdir()
        writeWorkflowAnalysisRecord(owner, file.path(folder, "analysis_record.json"))
        expect_identical(workflowSummarySaveStatus(owner, folder), "current")
        record <- jsonlite::read_json(file.path(folder, "analysis_record.json"), simplifyVector = FALSE)
        record$steps <- c(record$steps, record$steps[length(record$steps)])
        jsonlite::write_json(record, file.path(folder, "analysis_record.json"), auto_unbox = TRUE, null = "null", digits = NA)
        expect_identical(workflowSummarySaveStatus(owner, folder), "changed")
    })
}

# ---- proteomics (label-free and DIA with limpa) and transcriptomics, on the fixtures of their own files ----------------

borrowed <- lineBorrow(c("test-kit225-prot-norm-reset-source.R", "test-kit276-ruv-superseded.R",
    "test-kit264-trx-export-current.R"))

# Proteomics' integration input reads the lineage as far as the normalisation.
lineSame <- function(manager, fresh, until = c("normalized", "ruv_corrected")) {
    said <- lineDescription(manager, until)
    expected <- lineDescription(fresh, until)
    for (field in names(expected)) expect_identical(said[[field]], expected[[field]], info = field)
}

for (case in list(c("manual", "skip"), c("skip", "manual"))) {
    for (route in c("Reset", "run again")) {
        test_that(sprintf("label-free: RUV %s, then %s (%s): the record is that of the second run alone", case[[1L]],
            case[[2L]], route), {
            skip_if_not(workflowOwnerCapable())
            run <- function(fixture, norm, mode) {
                borrowed$kit225Click(fixture, norm, mode)
                borrowed$kit225Correlation(fixture, norm)
            }
            start <- function(envir) {
                fixture <- borrowed$kit225Owner("LFQ", envir = envir)
                borrowed$kit225LabelFreeChain(fixture)
                fixture
            }
            project <- start(environment())
            norm <- new.env(parent = emptyenv())
            run(project, norm, case[[1L]])
            if (identical(route, "Reset")) borrowed$kit225Reset(project, norm)
            run(project, norm, case[[2L]])
            fresh <- start(environment())
            run(fresh, new.env(parent = emptyenv()), case[[2L]])
            lineSame(project$manager, fresh$manager)
        })
    }
}

for (case in list(list(c("P", "C", "K"), c("P", "C")), list(c("P", "C"), c("P", "C", "K")),
    list(c("P", "C", "R"), c("P", "C")))) {
    test_that(sprintf("DIA with limpa: %s, Reset, %s: the record is that of the second run alone", paste(case[[1L]], collapse = ""),
        paste(case[[2L]], collapse = "")), {
        borrowed$k276Need()
        project <- borrowed$k276Start("in process")
        norm <- new.env(parent = emptyenv())
        borrowed$k276Journey(project, norm, "in process", case[[1L]])
        borrowed$kit225Reset(project, norm)
        borrowed$k276Journey(project, norm, "in process", case[[2L]])
        fresh <- borrowed$k276Start("in process")
        borrowed$k276Journey(fresh, new.env(parent = emptyenv()), "in process", case[[2L]])
        lineSame(project$manager, fresh$manager)
    })
}

for (case in list(c("k264Legacy2", "k264Design"), c("k264Design", "k264Legacy2"), c("k264Legacy2", "k264Legacy1"))) {
    for (route in c("Reset", "run again")) {
        test_that(sprintf("transcriptomics: %s, then %s (%s): the record is that of the second run alone", case[[1L]],
            case[[2L]], route), {
            skip_if_not_installed("edgeR")
            corpus <- module_ci_trx_corpus()
            run <- function(project, data, inputs) borrowed$k264Run(project, data, get(inputs, borrowed), borrowed$k264Start())
            project <- module_ci_trx_project(corpus)
            data <- omicNormReactiveState()
            run(project, data, case[[1L]])
            if (identical(route, "Reset")) {
                testthat::local_mocked_bindings(showNotification = function(...) NULL, .package = "shiny")
                # The page shows diagnostics of the run that the Reset is about to undo.
                shiny::isolate(data$ruv_diagnostics <- list(after = list(cheap = list(state = "undone"))))
                kit172Quiet(shiny::isolate(resetOmicNormHandler(project$workflow, data, function(...) NULL,
                    omicGuiConfig("transcriptomics"))))
                expect_null(shiny::isolate(data$ruv_diagnostics)$after)
            }
            run(project, data, case[[2L]])
            fresh <- module_ci_trx_project(corpus)
            run(fresh, omicNormReactiveState(), case[[2L]])
            lineSame(project$owner, fresh$owner, character())
        })
    }
}

# ---- the RUV diagnostics page: before and after "Compute", the page's products and the record's section ----------------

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

for (omic in c("lipidomics", "metabolomics")) {
    for (case in list(list(first = lineSettings(ruv = FALSE), second = lineSettings(k = 2L, declared = TRUE)),
        list(first = lineSettings(declared = TRUE), second = lineSettings(ruv = FALSE)),
        list(first = lineSettings(declared = TRUE), second = lineSettings(k = 2L, declared = TRUE)))) {
        test_that(sprintf("%s: diagnostics, RUV %s %s then %s %s: page and record are those of the second run alone", omic,
            case$first$ruv, case$first$k, case$second$ruv, case$second$k), {
            skip_if_not(workflowOwnerCapable())
            project <- lineProject(omic)
            lineCompute(project)
            lineRun(project, case$first)
            lineCompute(project)
            lineReset(project)
            at_reset <- lineCompute(project)
            lineRun(project, case$second)
            after <- lineCompute(project)
            fresh <- lineProject(omic)
            expected_reset <- lineCompute(fresh)
            lineRun(fresh, case$second)
            expected <- lineCompute(fresh)
            # At the Reset the project holds both parts from its start; a new one has both after its second request.
            expect_equal(at_reset$shuffle, expected_reset$shuffle, info = "at the Reset")
            for (part in c("cheap", "shuffle")) {
                expect_equal(after[[part]], expected[[part]], info = paste("after the second run,", part))
            }
        })
    }
}

# ---- "Undo last step" after a normalisation: one step back in the order things were done ------------------------------

# One press of the Quality Control tab's "Undo last step", confirmed (`registerOmicQcRevertObserver`). Returns the later
# pages' step marks after it, or NULL at its floor.
lineUndo <- function(owner, omic = "lipidomics") {
    history <- function() as.character(unlist(owner$getHistory()))
    before <- length(history())
    keys <- vapply(omicGuiConfig(omic)$shell$tabs, `[[`, "", "status_key")
    bus <- shiny::reactiveValues(state_manager = owner,
        tab_status = stats::setNames(as.list(rep("complete", length(keys))), keys))
    marks <- NULL
    testthat::local_mocked_bindings(showNotification = function(...) NULL, removeNotification = function(...) NULL,
        .package = "shiny")
    lineQuiet(shiny::testServer(function(input, output, session) {
        registerOmicQcRevertObserver(input, output, "undo_last", bus, "finalize_results", function() NULL,
            "Undid the last quality-control step to", "Undo last step")
    }, {
        session$setInputs(undo_last = 1L)
        session$setInputs(undo_last_confirm = 1L)
        marks <<- shiny::isolate(bus$tab_status)
    }))
    if (length(history()) < before) marks
}

lineSteps <- function(owner) {
    steps <- lineNoHashes(lapply(buildWorkflowAnalysisRecord(owner)$steps,
        function(step) step[c("operation", "state", "variant", "parameters", "outcomes", "preceded_by")]))
    stats::setNames(steps, vapply(steps, function(step) step$state, ""))
}

lineCommitted <- function(owner) owner$.context$snapshot$step_provenance[[owner$current_state]]$committed_at

# Undo to the floor. Every press reaches an older table, no step of the record loses what made it, the later pages are not
# marked complete and, with `status`, the differential analysis is current only for its own table. Returns the state
# each press reached.
lineUndoAll <- function(owner, omic, status = NULL) {
    analysed <- getWorkflowStateReference(owner)$entity_id
    before <- lineSteps(owner)
    reached <- character()
    at <- lineCommitted(owner)
    while (!is.null(marks <- lineUndo(owner, omic))) {
        state <- owner$current_state
        reached <- c(reached, state)
        press <- paste("Undo", length(reached), "to", state)
        said <- lineSteps(owner)
        now <- lineCommitted(owner)
        if (length(now)) expect_true(now < at, info = paste(press, "reaches an older table"))
        at <- now %||% at
        legacy <- names(Filter(function(step) identical(step$operation, "legacy"), said))
        known <- names(Filter(function(step) !identical(step$operation, "legacy"), before))
        expect_identical(intersect(legacy, known), character(), info = press)
        expect_false(any(unlist(marks[c("differential_analysis", "differential_expression")]) %in% "complete"), info = press)
        if (!is.null(status)) expect_identical(status(owner),
            if (identical(getWorkflowStateReference(owner)$entity_id, analysed)) "current" else "stale", info = press)
    }
    expect_gt(length(reached), 1L)
    reached
}

for (omic in c("lipidomics", "metabolomics")) {
    for (case in list(list(name = "Reset", first = lineSettings(ruv = FALSE), reset = TRUE, correlation = TRUE),
        list(name = "Reset after Skip", first = lineSettings(ruv = FALSE, correlation = FALSE), reset = TRUE,
            correlation = TRUE),
        list(name = "no Reset", first = NULL, reset = FALSE, correlation = TRUE))) {
        test_that(sprintf("%s: Undo after RUV and the filter (%s) goes back one step at a time", omic, case$name), {
            skip_if_not(workflowOwnerCapable())
            project <- lineProject(omic)
            prefix <- project$prefix
            if (!is.null(case$first)) lineRun(project, case$first)
            if (case$reset) lineReset(project)
            lineRun(project, lineSettings(correlation = case$correlation))
            steps <- lineSteps(project$owner)
            reached <- lineUndoAll(project$owner, omic, workflowDaResultStatus)
            expect_identical(reached[[1L]], paste0(prefix, "_ruv_corrected"))
            # The record at the RUV table is the analysed one without the filter.
            again <- lineProject(omic)
            if (!is.null(case$first)) lineRun(again, case$first)
            if (case$reset) lineReset(again)
            lineRun(again, lineSettings(correlation = case$correlation))
            lineUndo(again$owner, omic)
            expect_identical(lineSteps(again$owner), steps[names(steps) != paste0(prefix, "_correlation_filtered")])
        })
    }

    # A project written before a state saved again took the end of the history: its stored order is kept.
    test_that(sprintf("%s: a history in the old order gives the right record, also after Undo", omic), {
        skip_if_not(workflowOwnerCapable())
        old <- function(expr) {
            testthat::local_mocked_bindings(workflowHistoryAfterCommit = function(workflow_type, history, state_name) history)
            expr
        }
        project <- lineProject(omic)
        old({
            lineRun(project, lineSettings(ruv = FALSE))
            lineReset(project)
            lineRun(project, lineSettings())
        })
        expect_identical(utils::tail(as.character(unlist(project$owner$getHistory())), 1L), paste0(project$prefix, "_ruv_corrected"))
        fresh <- lineProject(omic)
        lineRun(fresh, lineSettings())
        lineSame(project$owner, fresh$owner, character())
        while (!is.null(lineUndo(project$owner, omic))) {
            said <- lineSteps(project$owner)
            expect_false(any(vapply(said, function(step) identical(step$operation, "legacy"), logical(1)) &
                names(said) != "initial"), info = project$owner$current_state)
        }
    })
}

for (route in c("Reset", "run again")) {
    test_that(sprintf("transcriptomics: Undo after a second RUV run (%s) goes back one step at a time", route), {
        skip_if_not_installed("edgeR")
        corpus <- module_ci_trx_corpus()
        project <- module_ci_trx_project(corpus)
        data <- omicNormReactiveState()
        borrowed$k264Run(project, data, borrowed$k264Legacy2, borrowed$k264Start())
        if (identical(route, "Reset")) kit172Quiet(shiny::isolate(resetTrxNormalisation(project$owner, data,
            project$workflow$config_list, function(...) NULL, function(...) NULL, function(...) NULL)))
        borrowed$k264Run(project, data, borrowed$k264Design, borrowed$k264Start())
        lineUndoAll(project$owner, "transcriptomics")
    })
}

# Proteomics' Undo and Reset take the history back with them; its order and provenance cut are unchanged.
test_that("label-free: Undo after a Reset and a second run goes back one step at a time", {
    skip_if_not(workflowOwnerCapable())
    project <- borrowed$kit225Owner("LFQ", envir = environment())
    borrowed$kit225LabelFreeChain(project)
    norm <- new.env(parent = emptyenv())
    borrowed$kit225Click(project, norm, "skip")
    borrowed$kit225Correlation(project, norm)
    borrowed$kit225Reset(project, norm)
    borrowed$kit225Click(project, norm, "manual")
    borrowed$kit225Correlation(project, norm)
    owner <- project$manager
    at <- lineCommitted(owner)
    history <- as.character(unlist(owner$getHistory()))
    while (length(history) > 2L && !qcUndoBelowFloor(history[[length(history) - 1L]])) {
        selectWorkflowStateReference(owner, history[[length(history) - 1L]])
        now <- lineCommitted(owner)
        expect_true(now < at, info = owner$current_state)
        at <- now
        history <- as.character(unlist(owner$getHistory()))
    }
    snapshot <- owner$.context$snapshot
    expect_identical(setdiff(names(snapshot$step_provenance), history), character())
})

# KNOWN, not repaired here: step settings are kept by state name. After a second run that skips the filter, Undo past the
# whole second run reaches the first run's filtered table, and the record gives the second run's settings for the steps
# before the filter. This test states that behaviour; it is to be turned round when settings are kept by table.
for (omic in c("lipidomics", "metabolomics")) {
    test_that(sprintf("KNOWN %s: Undo back to an earlier run's filtered table records the later run's standards", omic), {
        skip_if_not(workflowOwnerCapable())
        project <- lineProject(omic)
        prefix <- project$prefix
        standards <- function() lineSteps(project$owner)[[paste0(prefix, "_itsd_norm")]]$parameters
        lineRun(project, lineSettings(ruv = FALSE))
        first <- standards()
        lineReset(project)
        lineRun(project, lineSettings(ruv = FALSE, itsd = "hand", correlation = FALSE))
        second <- standards()
        expect_false(identical(first, second))
        while (!identical(project$owner$current_state, paste0(prefix, "_correlation_filtered")) &&
            !is.null(lineUndo(project$owner, omic))) NULL
        expect_identical(project$owner$current_state, paste0(prefix, "_correlation_filtered"))
        expect_identical(standards(), second)
    })
}

# ---- "Run Normalization" after each Undo ------------------------------------------------------------------------------

# What the run rule says at the table in use, as the tab holds it after that run: NULL or the name of the start it takes,
# else the refusal.
lineRunRule <- function(owner, omic, data) {
    tryCatch({
        omicNormRunStart(omicGuiConfig(omic)$binding$binding, owner, data)
        NA_character_
    }, omic_norm_input_normalised = function(condition) conditionMessage(condition))
}

# After every Undo the run is accepted, or its refusal names Undo and a further Undo reaches a table where it is accepted.
# Returns the numbers of the presses after which it was refused.
lineRunAfterEachUndo <- function(owner, omic, data) {
    refused <- integer()
    presses <- 0L
    while (!is.null(lineUndo(owner, omic))) {
        presses <- presses + 1L
        said <- lineRunRule(owner, omic, data)
        if (!is.na(said)) {
            refused <- c(refused, presses)
            expect_match(said, "Undo last step", fixed = TRUE, info = paste("Undo", presses, "to", owner$current_state))
        }
    }
    expect_true(is.na(lineRunRule(owner, omic, data)), info = paste("at the floor,", owner$current_state))
    refused
}

for (omic in c("lipidomics", "metabolomics")) {
    for (case in list(list(name = "Reset", first = lineSettings(ruv = FALSE), correlation = TRUE),
        list(name = "Reset after Skip", first = lineSettings(ruv = FALSE, correlation = FALSE), correlation = TRUE),
        list(name = "Reset, then Skip", first = lineSettings(), correlation = FALSE))) {
        test_that(sprintf("%s: Run Normalization works after each Undo (%s)", omic, case$name), {
            skip_if_not(workflowOwnerCapable())
            rerun <- function() {
                project <- lineProject(omic)
                lineRun(project, case$first)
                lineReset(project)
                data <- omicNormReactiveState()
                # The tab records the table a run started from.
                shiny::isolate(data$post_filter_obj <- getWorkflowStateReference(project$owner))
                lineRun(project, lineSettings(correlation = case$correlation))
                list(project = project, data = data)
            }
            # One Undo, then the run itself.
            once <- rerun()
            lineUndo(once$project$owner, omic)
            start <- omicNormRunStart(omicGuiConfig(omic)$binding$binding, once$project$owner, once$data)
            expect_identical(start, paste0(once$project$prefix, "_reset"))
            selectWorkflowStateReference(once$project$owner, start)
            lineRun(once$project, lineSettings(ruv = FALSE))
            fresh <- lineProject(omic)
            lineRun(fresh, lineSettings(ruv = FALSE))
            lineSame(once$project$owner, fresh$owner, character())
            # Every Undo: within the second run the run is always accepted.
            every <- rerun()
            steps <- which(as.character(unlist(every$project$owner$getHistory())) == paste0(every$project$prefix, "_reset"))
            within <- length(unlist(every$project$owner$getHistory())) - steps
            refused <- lineRunAfterEachUndo(every$project$owner, omic, every$data)
            expect_identical(refused[refused <= within], integer())
        })
    }
}

test_that("transcriptomics: Run Normalization works after each Undo of a second run", {
    skip_if_not_installed("edgeR")
    corpus <- module_ci_trx_corpus()
    project <- module_ci_trx_project(corpus)
    data <- omicNormReactiveState()
    borrowed$k264Run(project, data, borrowed$k264Legacy2, borrowed$k264Start())
    kit172Quiet(shiny::isolate(resetTrxNormalisation(project$owner, data, project$workflow$config_list,
        function(...) NULL, function(...) NULL, function(...) NULL)))
    borrowed$k264Run(project, data, borrowed$k264Design, borrowed$k264Start())
    expect_identical(lineRunAfterEachUndo(project$owner, "transcriptomics", data), integer())
})

# ---- a changed design saved after a normalisation, without a Reset ----------------------------------------------------

# A design save as the builder commits it: the design state is saved again and the later states are set aside
# (`runOmicsDesignCommitNow`, `cutOmicsDesignHistory`).
lineDesignSave <- function(owner, object, config, state) {
    owner$saveState(state, object, config, "Design saved again")
    cutOmicsDesignHistory(owner, state)
}

for (omic in c("lipidomics", "metabolomics")) for (reset in c(FALSE, TRUE)) {
    test_that(sprintf("%s: a design saved after RUV%s leaves the old run out of the record", omic,
        if (reset) " and a Reset" else ""), {
        skip_if_not(workflowOwnerCapable())
        redo <- function(first) {
            project <- lineProject(omic)
            prefix <- project$prefix
            design <- paste0(prefix, "_raw_data_s4")
            if (first) {
                lineRun(project, lineSettings(declared = TRUE))
                lineCompute(project)
                if (reset) lineReset(project)
                lineDesignSave(project$owner, project$object, project$workflow$config_list, design)
                # Only the design's table and what came before it are left, as before the order of the history changed.
                expect_identical(utils::tail(as.character(unlist(project$owner$getHistory())), 1L), design)
                expect_false(any(grepl("normalized|ruv|correlation|log2|qc_complete", unlist(project$owner$getHistory()))))
                expect_identical(vapply(buildWorkflowAnalysisRecord(project$owner)$steps,
                    function(step) step$state, ""), as.character(unlist(project$owner$getHistory())))
                expect_length(buildWorkflowAnalysisRecord(project$owner)$ruv_diagnostics, 0L)
            } else {
                lineDesignSave(project$owner, project$object, project$workflow$config_list, design)
            }
            lineQc(project, omic, prefix)
            lineRun(project, lineSettings(ruv = FALSE, correlation = FALSE))
            project
        }
        project <- redo(TRUE)
        fresh <- redo(FALSE)
        lineSame(project$owner, fresh$owner, character())
        expect_length(readRuvDiagnosticsOfHead(project$owner)$after, 0L)
        # Each Undo gives the same table as in the project that never ran the first analysis.
        repeat {
            marks <- lineUndo(project$owner, omic)
            expect_identical(is.null(marks), is.null(lineUndo(fresh$owner, omic)))
            expect_identical(project$owner$current_state, fresh$owner$current_state)
            expect_identical(lineSteps(project$owner), lineSteps(fresh$owner), info = project$owner$current_state)
            if (is.null(marks)) break
        }
    })
}

test_that("transcriptomics: a design saved after RUV leaves the old run out of the record", {
    skip_if_not_installed("edgeR")
    corpus <- module_ci_trx_corpus()
    project <- module_ci_trx_project(corpus)
    design <- getWorkflowStateReference(project$owner, "trx_raw_data_s4")
    object <- withWorkflowStateScope(project$owner, function() project$owner$getState("trx_raw_data_s4"))
    borrowed$k264Run(project, omicNormReactiveState(), borrowed$k264Design, borrowed$k264Start())
    lineDesignSave(project$owner, object, list(), "trx_raw_data_s4")
    history <- as.character(unlist(project$owner$getHistory()))
    expect_identical(utils::tail(history, 1L), "trx_raw_data_s4")
    expect_false("trx_ruvs" %in% history)
    expect_identical(vapply(buildWorkflowAnalysisRecord(project$owner)$steps, function(step) step$state, ""), history)
})
