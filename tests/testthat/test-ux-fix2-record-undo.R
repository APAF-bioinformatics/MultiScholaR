# The record around "Undo last step", "Run Normalization" after it, and a design saved after a normalisation. The
# projects and helpers are those of test-ux-fix2-record-line*.R.
library(testthat)

for (file in c("helper-ux-fix2-record-line.R", "test-ux-fix2-record-line-prot-trx.R")) {
    for (expression in parse(testthat::test_path(file))) {
        if (is.call(expression) && identical(expression[[1L]], as.name("<-"))) eval(expression)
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

# After a second run that skips the filter, Undo past the whole second run reaches the first run's filtered table, whose
# normalisation names now hold the second run: the steps kept with that table give its own settings.
for (omic in c("lipidomics", "metabolomics")) {
    test_that(sprintf("%s: Undo back to an earlier run's filtered table gives that run's own standards", omic), {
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
        expect_identical(standards(), first)
        # The differential analysis run again here lets Save, Copy and Report complete.
        lineQuiet(get(sprintf("run%sReferenceDaAnalysis", if (omic == "lipidomics") "Lipid" else "Metab"))(project$owner,
            getWorkflowStateReference(project$owner), list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05,
                treat_lfc_cutoff = 0), project$workflow$contrasts_tbl))
        expect_no_error(assertWorkflowSummaryDaCurrent(project$workflow, omic, project$paths))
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
            # The projects live as long as the test, not the helper that makes them.
            test <- environment()
            rerun <- function() {
                project <- lineProject(omic, test)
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
        # The projects live as long as the test, not the helper that makes them.
        test <- environment()
        redo <- function(first) {
            project <- lineProject(omic, test)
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
        # The integration input's lineage is read, as its callers read it, as far as the normalisation.
        lineSame(project$owner, fresh$owner, paste0(project$prefix, c("_itsd_norm", "_qc_complete")))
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

# ---- the integration input and the RUV diagnostics of an earlier run's table, after "Undo last step" -------------------

# Run 1 (RUV with one factor, the filter), "Reset", run 2 (two factors, standards picked by hand, Skip) with its
# diagnostics computed, then Undo back to run 1's filtered table: the names before it now hold run 2's tables. Each
# reader gives run 1's numbers, from the steps kept with the table; without them (a project saved by an earlier
# version) it gives nothing, and never run 2's.
for (omic in c("lipidomics", "metabolomics")) for (kept in c(TRUE, FALSE)) {
    test_that(sprintf("%s: integration input and diagnostics after Undo to an earlier run's table (%s)", omic,
        if (kept) "steps kept with the table" else "an earlier version's project"), {
        skip_if_not(workflowOwnerCapable())
        test <- environment()
        if (!kept) testthat::local_mocked_bindings(workflowStoredLine = function(snapshot) NULL, .package = "MultiScholaR")
        first <- lineSettings(declared = TRUE)
        project <- lineProject(omic, test)
        prefix <- project$prefix
        lineRun(project, first)
        lineReset(project)
        lineRun(project, lineSettings(k = 2L, declared = TRUE, itsd = "hand", correlation = FALSE))
        lineCompute(project)
        while (!identical(project$owner$current_state, paste0(prefix, "_correlation_filtered")) &&
            !is.null(lineUndo(project$owner, omic))) NULL
        expect_identical(project$owner$current_state, paste0(prefix, "_correlation_filtered"))
        fresh <- lineProject(omic, test)
        lineRun(fresh, first)
        # The second run's diagnostics are not this table's.
        expect_length(readRuvDiagnosticsOfHead(project$owner)$after, 0L)
        expect_length(buildWorkflowAnalysisRecord(project$owner)$ruv_diagnostics, 0L)
        binding <- if (identical(omic, "lipidomics")) lipidomicsDeclarationBinding else metabolomicsDeclarationBinding
        if (kept) {
            head <- project$owner$.context$snapshot
            said <- lineValues(project)
            # The view over the line's tables is for reading only: the head is as it was.
            expect_identical(project$owner$.context$snapshot, head)
            expected <- lineValues(fresh)
            for (field in names(expected)) expect_equal(said[[field]], expected[[field]], info = field)
            expect_identical(said$integration$manifest$correction$views[[1L]]$k, 1L)
            expect_equal(lineCompute(project), lineCompute(fresh))
        } else {
            expect_null(withWorkflowStateScope(project$owner, function() omicsIntegrationInputSource(binding, project$owner)))
            expect_null(withWorkflowStateScope(project$owner, function() ruvDiagnosticsRunState(project$owner, prefix)))
        }
    })
}

# RNA has one normalisation table, which a later run replaces: Undo reaches no earlier run's, and nothing of the later
# run is given for the table Undo reaches.
test_that("transcriptomics: integration input and diagnostics after Undo of a second run give nothing of it", {
    skip_if_not_installed("edgeR")
    corpus <- module_ci_trx_corpus()
    project <- module_ci_trx_project(corpus)
    owner <- project$owner
    data <- omicNormReactiveState()
    borrowed$k264Run(project, data, borrowed$k264Legacy2, borrowed$k264Start())
    kit172Quiet(shiny::isolate(resetTrxNormalisation(owner, data, project$workflow$config_list,
        function(...) NULL, function(...) NULL, function(...) NULL)))
    borrowed$k264Run(project, data, borrowed$k264Design, borrowed$k264Start())
    for (part in c("cheap")) lineQuiet(withWorkflowStateScope(owner, function() {
        display <- computeWorkflowOmicsRuvDiagnosticsAction(owner, list(operation = "trx_ruv_diagnostics",
            parameters = list(stage = "after", part = part, requested = FALSE, control_ids = character(), offset = 0),
            input_references = list(state = getWorkflowStateReference(owner))), NULL)$display
        if (!is.null(display$message)) stop(display$message)
        acceptRuvDiagnosticsProduct(owner, display)
    }))
    expect_length(readRuvDiagnosticsOfHead(owner)$after, 1L)
    lineUndo(owner, "transcriptomics")
    expect_false(identical(owner$current_state, "trx_ruvs"))
    expect_length(readRuvDiagnosticsOfHead(owner)$after, 0L)
    expect_null(withWorkflowStateScope(owner, function() trxIntegrationInputSource(owner)))
    expect_null(withWorkflowStateScope(owner, function() ruvDiagnosticsRunState(owner, "trx")))
})
