# G1-42 audit (a79cbd97): after a good Save, a refused or failed Save leaves its own result on the page, and a file for
# the integration without a manifest (version 0.4.1.2) is never deleted. Synthetic data.

# The harnesses of KIT-207 and KIT-228, taken from their files (their function definitions only; those files run as before).
for (file in c("test-kit207-summary-head-guard.R", "test-kit228-integration-input-refused-save.R")) {
    for (expression in parse(testthat::test_path(file))) {
        if (is.call(expression) && identical(expression[[1L]], as.name("<-"))) eval(expression)
    }
}

# The Summary's own press (`omicSummarySave`); returns what the page's text holds after it.
pageSave <- function(workflow, omic, dirs, config = omicGuiConfig(omic)$summary, output = new.env(), env = parent.frame()) {
    testthat::local_mocked_bindings(renderText = function(expr, ...) expr, .package = "shiny")
    testthat::local_mocked_bindings(omicSummaryNotify = function(message, type, duration) {
        output$said <- c(output$said, message)
    }, workflowOmicsManagedActions = function(omic_type) NULL)
    kit172Quiet(utils::capture.output(shiny::isolate(omicSummarySave(output, new.env(), "later", "", dirs, omic, workflow,
        config))))
    output
}

# The shared "Undo last step" button, pressed until the current state is `until`.
pressUndo <- function(manager, until, omic) {
    bus <- shiny::reactiveValues(state_manager = manager, tab_status = list())
    kit172Quiet(utils::capture.output(shiny::testServer(function(input, output, session) {
        registerOmicQcRevertObserver(input, output, "undo_last", bus, "results", function() NULL, "Undid to",
            "Undo last step")
    }, {
        press <- 0L
        while (press < 10L && !identical(manager$current_state, until)) {
            press <- press + 1L
            session$setInputs(undo_last = press)
            session$setInputs(undo_last_confirm = press)
        }
    })))
    expect_identical(manager$current_state, until, info = paste("Undo precondition", omic))
}

failingWrite <- function(omic) {
    config <- omicGuiConfig(omic)$summary
    config$integration$operation <- NULL
    config$integration$requires <- NULL
    config$integration$write <- function(workflowData, path, object = NULL, sourceDir = NULL, saveRDSFn = saveRDS)
        stop("made-up failure while writing")
    config
}

expectFailedPage <- function(page, reason, info) {
    text <- page$session_summary
    expect_match(text, "^This Save did not finish\\.\nTime: ", info = info)
    expect_match(text, reason, fixed = TRUE, info = info)
    expect_false(grepl("Parameters saved|Integration file:", text), info = paste(info, text))
}

# A good Save, then: a failure while writing, and the table back at quality control.
goodThenFailures <- function(workflow, omic, dirs, qc, refusal) {
    page <- pageSave(workflow, omic, dirs)
    expect_match(page$session_summary, "Parameters saved", info = paste(omic, paste(page$said, collapse = " | ")))
    pageSave(workflow, omic, dirs, failingWrite(omic), page)
    expectFailedPage(page, "made-up failure while writing", paste(omic, "writing"))
    pageSave(workflow, omic, dirs, output = page)
    expect_match(page$session_summary, "Parameters saved", info = omic)
    pressUndo(workflow$state_manager, qc, omic)
    pageSave(workflow, omic, dirs, output = page)
    expectFailedPage(page, refusal, paste(omic, "undone"))
}

for (class in c("lipid", "metab")) local({
    class <- class
    omic <- k194Omic(class)
    test_that(paste("after a good Save the page shows the later Save's own failure:", omic), {
        skip_if_not(workflowOwnerCapable())
        root <- withr::local_tempdir()
        seen <- k194Notes()
        q <- k207Normalised(file.path(root, "a"), class, da = TRUE)
        goodThenFailures(q$fx$workflow, omic, k207Dirs(file.path(root, "p"), omic), paste0(q$fx$prefix, "_qc_complete"),
            "not the result of the last normalisation")
        # the correlation filter applied again: the analysis shown is of another table
        again <- k207Normalised(file.path(root, "b"), class, da = TRUE)
        dirs <- k207Dirs(file.path(root, "p2"), omic)
        page <- pageSave(again$fx$workflow, omic, dirs)
        expect_match(page$session_summary, "Parameters saved", info = omic)
        k194Apply(again$fx, again$nd, threshold = 0.4)
        pageSave(again$fx$workflow, omic, dirs, output = page)
        expectFailedPage(page, "run on an earlier table", paste(omic, "filter again"))
    })
})

test_that("after a good Save the page shows the later Save's own failure: transcriptomics", {
    skip_if_not_installed("edgeR")
    seen <- new.env(parent = emptyenv())
    seen$notes <- character()
    project <- module_ci_trx_project(module_ci_trx_corpus())
    nd <- omicNormReactiveState()
    k194TrxRun(project, nd, list(ruv_mode = "manual", ruv_k = 2L, ruv_percentage = 10), seen)
    expect_identical(project$owner$current_state, "trx_ruvs", info = paste("run precondition:", paste(seen$notes, collapse = " | ")))
    kit172Quiet(runTrxReferenceRuviiiExport(project$owner, "group"))
    goodThenFailures(project$workflow, "transcriptomics", project$project_dirs, "trx_qc_complete",
        "not the result of the last normalisation")
})

test_that("after a good Save the page shows the later Save's own failure: proteomics", {
    root <- withr::local_tempdir()
    owner <- k228ProtOwner(root)
    withr::defer(closeDIAStateAdapter(owner$manager))
    testthat::local_mocked_bindings(createWorkflowArgsFromConfig = function(...) "study_parameters.txt",
        writeWorkflowAnalysisRecord = function(...) NULL)
    dirs <- k207Dirs(file.path(root, "p"), "proteomics")
    page <- pageSave(owner$workflow, "proteomics", dirs)
    expect_match(page$session_summary, "Parameters saved", info = paste(page$said, collapse = " | "))
    pageSave(owner$workflow, "proteomics", dirs, failingWrite("proteomics"), page)
    expectFailedPage(page, "made-up failure while writing", "proteomics writing")
    pageSave(owner$workflow, "proteomics", dirs, output = page)
    expect_match(page$session_summary, "Parameters saved")
    testthat::local_mocked_bindings(assertWorkflowSummaryDaCurrent = function(...) rlang::abort("made-up earlier table",
        class = "workflow_summary_da_stale"))
    pageSave(owner$workflow, "proteomics", dirs, output = page)
    expectFailedPage(page, "made-up earlier table", "proteomics filter again")
})

# A file as version 0.4.1.2 left it: a finished table at the top of the integration folder and no manifest.
olderFile <- function(dirs, omic) {
    folder <- k207IntegrationDir(dirs[[omic]])
    dir.create(folder, recursive = TRUE, showWarnings = FALSE)
    name <- if (omic == "transcriptomics") "transcriptomics_normalized_data.tsv" else paste0(omic, "_later_final_s4.RDS")
    writeLines("made by 0.4.1.2", file.path(folder, name))
    file.path(folder, name)
}

for (omic in c("proteomics", "lipidomics", "metabolomics", "transcriptomics")) local({
    omic <- omic
    test_that(paste("a refused Save keeps and names a file without a manifest:", omic), {
        root <- withr::local_tempdir()
        dirs <- k207Dirs(root, omic)
        file <- olderFile(dirs, omic)
        store <- file.path(root, "store")
        dir.create(store)
        bus <- list2env(list(state_manager = newDIAStateAdapter(newWorkflowEntityStore(store, "k", "DIA"),
            WorkflowState$new(audit_enabled = FALSE))))
        bus$state_manager$.context$reference_states <- TRUE
        withr::defer(closeDIAStateAdapter(bus$state_manager))
        page <- pageSave(bus, omic, dirs)
        expect_identical(readLines(file), "made by 0.4.1.2")
        expect_match(page$session_summary, "This Save did not finish", fixed = TRUE, info = omic)
        expect_match(page$session_summary, paste0("is kept in ", dirname(file), ": ", basename(file),
            ". The Integration page cannot read this older file."), fixed = TRUE, info = page$session_summary)
        expect_false(any(grepl("was removed", page$said, fixed = TRUE)), info = omic)
    })
})

test_that("a good Save sets a file without a manifest aside, says so, and no later Save removes it", {
    skip_if_not(workflowOwnerCapable())
    root <- withr::local_tempdir()
    seen <- k194Notes()
    q <- k207Normalised(file.path(root, "a"), "lipid", da = TRUE)
    dirs <- k207Dirs(file.path(root, "p"), "lipidomics")
    file <- olderFile(dirs, "lipidomics")
    aside <- file.path(dirname(file), paste0("earlier_", basename(file)))
    # a failure first: the file stays under its own name
    page <- pageSave(q$fx$workflow, "lipidomics", dirs, failingWrite("lipidomics"))
    expect_true(file.exists(aside))
    expect_match(page$session_summary, paste0("was set aside in ", dirname(file), ": ", basename(aside)), fixed = TRUE)
    file.rename(aside, file)
    page <- pageSave(q$fx$workflow, "lipidomics", dirs)
    expect_match(page$session_summary, "Parameters saved", info = paste(page$said, collapse = " | "))
    expect_match(page$session_summary, paste0("was set aside in ", dirname(file), ": ", basename(aside)), fixed = TRUE)
    expect_identical(readLines(aside), "made by 0.4.1.2")
    pageSave(q$fx$workflow, "lipidomics", dirs, output = page)
    expect_identical(readLines(aside), "made by 0.4.1.2")
    # refused before writing: kept under its own name
    other <- k207Dirs(file.path(root, "p2"), "lipidomics")
    file <- olderFile(other, "lipidomics")
    pressUndo(q$fx$workflow$state_manager, "lipid_qc_complete", "lipidomics")
    page <- pageSave(q$fx$workflow, "lipidomics", other)
    expect_identical(readLines(file), "made by 0.4.1.2")
    expect_match(page$session_summary, "is kept in ", fixed = TRUE)
})

test_that("a kept earlier input is said to belong to the earlier data once other data are open", {
    skip_if_not(workflowOwnerCapable())
    root <- withr::local_tempdir()
    seen <- k194Notes()
    q <- k194Fixture(file.path(root, "a"), "lipid")
    k194Defer(q)
    dirs <- k207Dirs(file.path(root, "p"), "lipidomics")
    input <- k228Folder(dirs, "lipidomics")
    dir.create(input, recursive = TRUE)
    writeLines("{\"earlier\": true}", k228Manifest(input))
    page <- pageSave(q$workflow, "lipidomics", dirs)
    expect_match(page$session_summary, "so it belongs to the earlier data. This Save wrote none.", fixed = TRUE)
    expect_identical(readLines(k228Manifest(input)), "{\"earlier\": true}")
})
