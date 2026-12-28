# Each saved table of lipidomics, metabolomics and transcriptomics keeps the presses that made it, with each press's own
# settings and rows. A step pressed twice is told twice; a line that is not whole, or cannot be made, is not used and
# the record walks the state names, as for a project saved by an earlier version; no step is ever lost to it.
library(testthat)

for (expression in parse(testthat::test_path("helper-ux-fix2-record-line.R"))) {
    if (is.call(expression) && identical(expression[[1L]], as.name("<-"))) eval(expression)
}

storedDesign <- function(omic, env = parent.frame()) {
    lipid <- identical(omic, "lipidomics")
    fixture <- (if (lipid) lipidDeclarationsOwner else metabDeclarationsOwner)(withr::local_tempdir(.local_envir = env))
    withr::defer(closeDIAStateAdapter(fixture$owner), envir = env)
    c(fixture, list(omic = omic, prefix = if (lipid) "lipid" else "metab"))
}

storedPress <- function(project, action, percentile = 1) {
    lipid <- identical(project$omic, "lipidomics")
    config <- project$workflow$config_list
    lineQuiet(switch(action,
        I = (if (lipid) runLipidReferenceIntensityFilter else runMetabReferenceIntensityFilter)(project$owner, percentile,
            0.5, config, hydrate = FALSE),
        D = (if (lipid) runLipidReferenceDuplicateResolution else runMetabReferenceDuplicateResolution)(project$owner,
            config, hydrate = FALSE)))
}

storedSteps <- function(owner) buildWorkflowAnalysisRecord(owner)$steps
storedStates <- function(owner) vapply(storedSteps(owner), function(step) step$state, "")

storedFacts <- function(owner) {
    folder <- withr::local_tempdir()
    writeWorkflowAnalysisRecord(owner, file.path(folder, "analysis_record.json"))
    reportStepFacts(folder)
}

# The head as an earlier version wrote it, or with one field changed.
storedEdit <- function(owner, edit) publishWorkflowStateHead(owner$.context, edit(owner$.context$snapshot))

for (omic in c("lipidomics", "metabolomics")) {
    test_that(sprintf("%s: duplicates, intensity filter, duplicates: each press is listed and told with its own rows", omic), {
        skip_if_not(workflowOwnerCapable())
        project <- storedDesign(omic)
        for (action in c("D", "I", "D")) storedPress(project, action)
        prefix <- project$prefix
        steps <- storedSteps(project$owner)
        states <- vapply(steps, function(step) step$state, "")
        duplicates <- paste0(prefix, "_duplicates_resolved")
        expect_identical(states[states != "initial"], c(paste0(prefix, "_raw_data_s4"), duplicates,
            paste0(prefix, "_intensity_filtered"), duplicates))
        rows <- vapply(steps[states != "initial"], function(step) as.integer(step$dimensions$rows), 1L)
        expect_lt(rows[[2L]], rows[[1L]])
        expect_identical(rows[[4L]], rows[[3L]])
        noun <- if (identical(omic, "lipidomics")) "lipid" else "metabolite"
        text <- reportOmicsDuplicateText(storedFacts(project$owner), prefix, noun)
        expect_match(text, "was run 2 times; each run is described below, in the order done.", fixed = TRUE)
        expect_match(text, sprintf("Run 1: .*Of %d rows, %d remained[.] Run 2: .*It removed none [(]%d rows[)][.]",
            rows[[1L]], rows[[2L]], rows[[3L]]))
    })

    test_that(sprintf("%s: the intensity filter pressed twice with other settings: each press keeps its own", omic), {
        skip_if_not(workflowOwnerCapable())
        project <- storedDesign(omic)
        storedPress(project, "D")
        storedPress(project, "I", 1)
        storedPress(project, "I", 5)
        prefix <- project$prefix
        noun <- if (identical(omic, "lipidomics")) "lipid" else "metabolite"
        setting <- paste0(noun, "s_intensity_cutoff_percentile")
        used <- function(steps) unlist(lapply(Filter(function(step) identical(step$state,
            paste0(prefix, "_intensity_filtered")), steps), function(step) unlist(lapply(Filter(function(p)
                identical(p$name, setting), step$parameters), function(p) decodeWorkflowRecordValue(p$value)))))
        expect_equal(used(storedSteps(project$owner)), c(1, 5))
        text <- reportOmicsIntensityText(storedFacts(project$owner), prefix, paste0(noun, "s"), noun)
        expect_match(text, "The intensity filter was run 2 times", fixed = TRUE)
        expect_match(text, "Run 1: .*1st percentile.*Run 2: .*5th percentile")
        folder <- withr::local_tempdir()
        lineQuiet(createWorkflowArgsFromConfig("stored line", source_dir_path = folder,
            workflow_data = list(state_manager = project$owner, config_list = project$workflow$config_list)))
        lines <- readLines(file.path(folder, "study_parameters.txt"))
        expect_length(grep(paste0(": ", prefix, "_intensity_filter]"), lines, fixed = TRUE), 2L)
        said <- grep(paste0("^  ", setting, " "), lines, value = TRUE)
        expect_identical(sub("^.*= ", "", said), c("1", "5"))
    })

    test_that(sprintf("%s: steps that cannot be kept never fail or lose a step, and the record walks the names", omic), {
        skip_if_not(workflowOwnerCapable())
        project <- storedDesign(omic)
        storedPress(project, "D")
        warned <- character()
        local({
            testthat::local_mocked_bindings(workflowRecordStep = function(...) stop("no facts"))
            testthat::local_mocked_bindings(log_warn = function(...) warned <<- c(warned, paste(unlist(list(...)), collapse = " ")),
                .package = "logger")
            storedPress(project, "I")
        })
        expect_identical(project$owner$current_state, paste0(project$prefix, "_intensity_filtered"))
        expect_true(any(grepl("could not be kept with it: no facts", warned, fixed = TRUE)), info = warned)
        expect_null(workflowStoredLine(project$owner$.context$snapshot))
        # The next step has no line either: what made its input is not known.
        storedPress(project, "D")
        expect_null(workflowStoredLine(project$owner$.context$snapshot))
        expect_identical(storedStates(project$owner), as.character(unlist(project$owner$getHistory())))
    })

    test_that(sprintf("%s: a line with a press missing is not used at all", omic), {
        skip_if_not(workflowOwnerCapable())
        project <- storedDesign(omic)
        for (action in c("D", "I", "D")) storedPress(project, action)
        expect_length(workflowStoredLine(project$owner$.context$snapshot), 4L)
        storedEdit(project$owner, function(snapshot) {
            snapshot$line_steps <- snapshot$line_steps[-2L]
            snapshot
        })
        expect_null(workflowStoredLine(project$owner$.context$snapshot))
        expect_identical(storedStates(project$owner), as.character(unlist(project$owner$getHistory())))
        storedPress(project, "I")
        expect_null(workflowStoredLine(project$owner$.context$snapshot))
    })

    test_that(sprintf("%s: a project saved by an earlier version keeps the walk, and a saved design starts a line", omic), {
        skip_if_not(workflowOwnerCapable())
        project <- storedDesign(omic)
        storedEdit(project$owner, function(snapshot) {
            snapshot$line_steps <- NULL
            snapshot$step_provenance <- lapply(snapshot$step_provenance, function(entry) {
                entry[c("line", "line_table")] <- NULL
                entry
            })
            snapshot
        })
        for (action in c("D", "I", "D")) storedPress(project, action)
        expect_null(workflowStoredLine(project$owner$.context$snapshot))
        expect_identical(storedStates(project$owner), as.character(unlist(project$owner$getHistory())))
        state <- paste0(project$prefix, "_raw_data_s4")
        lineQuiet({
            project$owner$saveState(state, project$object, project$workflow$config_list, "Design saved again")
            cutOmicsDesignHistory(project$owner, state)
        })
        expect_length(workflowStoredLine(project$owner$.context$snapshot), 1L)
    })

    test_that(sprintf("%s: a session saved and loaded keeps every press, and undone runs do not pile up", omic), {
        skip_if_not(workflowOwnerCapable())
        sessions <- lineBorrow(c("test-workflow-omics-sessions.R", "test-ux-fix2-omics-session.R"))
        case <- sessions$omicsSessionCase(omic)
        project <- storedDesign(omic)
        for (action in c("D", "I", "D")) storedPress(project, action)
        lineQuiet(commitWorkflowOmicsStoreStep(project$owner, paste0(project$prefix, "_qc_finalize"),
            paste0(project$prefix, "_qc_complete"), project$workflow$config_list, "QC complete"))
        project$start <- getWorkflowStateReference(project$owner)
        sizes <- integer()
        for (run in 1:3) {
            lineRun(project, lineSettings(ruv = FALSE))
            sizes <- c(sizes, length(project$owner$.context$snapshot$line_steps))
            if (run < 3L) lineReset(project)
        }
        # Every press held is listed by some table.
        snapshot <- project$owner$.context$snapshot
        listed <- unlist(lapply(snapshot$step_provenance, function(entry) entry$line))
        expect_identical(setdiff(names(snapshot$line_steps), listed), character())
        expect_identical(sizes[[3L]], sizes[[2L]])
        project$workflow$design_matrix <- project$object@design_matrix
        project$workflow$qc_params <- list(min_pearson_correlation_threshold = 0.5)
        project$workflow[[case$counts_field]] <- list(n = 1L)
        lineQuiet(sessions$omicsSessionExport(case, project$workflow, project$source_dir))
        files <- list.files(project$source_dir, full.names = TRUE)
        files <- files[!dir.exists(files)]
        loaded <- lineQuiet(sessions$omicsParityLoad(case, files, withr::local_tempdir()))
        owner <- loaded$workflow$state_manager
        expect_false(is.null(workflowStoredLine(owner$.context$snapshot)))
        told <- function(manager) lapply(storedSteps(manager), function(step) step[c("state", "operation", "parameters",
            "outcomes", "dimensions", "committed_at", "result_entity_id", "input_entity_ids")])
        expect_identical(told(owner), told(project$owner))
    })
}

test_that("transcriptomics: the expression filter pressed twice more is told three times, with each press's genes", {
    skip_if_not(workflowOwnerCapable())
    skip_if_not_installed("edgeR")
    project <- module_ci_trx_project(module_ci_trx_corpus())
    owner <- project$owner
    # The project has run the filter once already.
    for (press in 1:2) lineQuiet(runTrxReferenceExpressionFilter(owner, list()))
    states <- storedStates(owner)
    expect_identical(sum(states == "trx_expression_filtered"), 3L)
    facts <- storedFacts(owner)
    text <- reportTrxExpressionFilterText(facts)
    expect_match(text, "The expression filter was run 3 times", fixed = TRUE)
    before <- vapply(facts$steps[facts$states == "trx_expression_filtered"], function(step)
        as.integer(step$outcomes$genes_before), 1L)
    expect_match(text, sprintf("Run 1: .*[(]%d genes before filtering.*Run 2: .*[(]%d genes before filtering.*Run 3: .*[(]%d genes before filtering",
        before[[1L]], before[[2L]], before[[3L]]))
})

test_that("a kept step of the wrong type leaves the whole line unused", {
    snapshot <- list(current_state = "a", states = list(a = list(entity_id = "1")),
        step_provenance = list(a = list(line = "1", line_table = "1")), line_steps = list("1" = list(state = "a")))
    expect_length(workflowStoredLine(snapshot), 1L)
    snapshot$line_steps[["1"]] <- "altered by hand"
    expect_null(workflowStoredLine(snapshot))
})
