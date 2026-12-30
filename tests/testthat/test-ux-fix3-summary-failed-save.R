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

# The other routes that remove an omic's earlier input: Undo, design saved again, import; a session load calls the same
# function. Without a manifest the file is set aside, never deleted; a second time takes the next free name.
asideNames <- function(file, count) {
    file.path(dirname(file), paste0(c("earlier_", sprintf("earlier_%d_", seq_len(count - 1L) + 1L))[seq_len(count)],
        basename(file)))
}

for (omic in c("proteomics", "lipidomics", "metabolomics", "transcriptomics")) local({
    omic <- omic
    test_that(paste("the removal every route uses sets a file without a manifest aside:", omic), {
        root <- withr::local_tempdir()
        dirs <- k207Dirs(root, omic)
        for (count in 1:2) {
            file <- olderFile(dirs, omic)
            result <- removeOmicIntegrationInput(dirname(file), omic)
            expect_identical(attr(result, "set_aside"), asideNames(file, count)[[count]])
            expect_false(file.exists(file))
        }
        expect_identical(vapply(asideNames(file, 2L), readLines, "", USE.NAMES = FALSE), rep("made by 0.4.1.2", 2L))
        # the integration's search takes nothing from them
        expect_false(any(grepl("earlier_", unlist(integrationScanProject(dirname(file))), fixed = TRUE)))
        # with a manifest the folder and the file beside it are removed as before
        file <- olderFile(dirs, omic)
        dir.create(k228Folder(dirs, omic))
        writeLines("{}", k228Manifest(k228Folder(dirs, omic)))
        result <- removeOmicIntegrationInput(dirname(file), omic)
        expect_null(attr(result, "set_aside"))
        expect_false(file.exists(file))
        expect_false(dir.exists(k228Folder(dirs, omic)))
    })
    test_that(paste("Undo and a design saved again set the file aside and say so once:", omic), {
        root <- withr::local_tempdir()
        dirs <- k207Dirs(root, omic)
        file <- olderFile(dirs, omic)
        seen <- k194Notes()
        bus <- shiny::reactiveValues(tab_status = list(session_summary = "pending"))
        utils::capture.output(suppressMessages(suppressWarnings(shiny::testServer(mod_omic_summary_server,
            args = list(project_dirs = dirs, omic_type = omic, experiment_label = "later", workflow_data = bus,
                config = omicGuiConfig(omic)$summary), {
                session$flushReact()
                workflow_data$analysis_undone <- list(steps = "session_summary")
                session$flushReact()
            }))))
        expect_identical(readLines(asideNames(file, 1L)), "made by 0.4.1.2")
        expect_identical(sum(grepl(paste0("was set aside in ", dirname(file), ": earlier_", basename(file)), seen$notes,
            fixed = TRUE)), 1L, info = paste(seen$notes, collapse = " | "))
        expect_false(any(grepl("was removed", seen$notes, fixed = TRUE)))
        file <- olderFile(dirs, omic)
        said <- character()
        shiny::isolate(completeOmicsDesignCut(shiny::reactiveValues(tab_status = list()), omic, dirs[[omic]],
            notify = function(text, ...) said <<- c(said, text)))
        expect_identical(readLines(asideNames(file, 2L)[[2L]]), "made by 0.4.1.2")
        expect_length(said, 1L)
        expect_match(said, paste0("was set aside in ", dirname(file), ": earlier_2_", basename(file)), fixed = TRUE)
        expect_false(grepl("was removed", said, fixed = TRUE))
    })
})

test_that("an organism taken from an import sets the file aside and hands the sentence to the caller's notice", {
    root <- withr::local_tempdir()
    dirs <- k207Dirs(root, "proteomics")
    file <- olderFile(dirs, "proteomics")
    testthat::local_mocked_bindings(protDesignOrganismSource = function(...) NULL, recordWorkflowOrganism = function(...) NULL,
        invalidateProtAnnotations = function(...) NULL, setOmicsDaBack = function(...) NULL)
    text <- shiny::isolate(carryProtDesignOrganism(shiny::reactiveValues(), dirs$proteomics, 10090L, "Mus musculus"))
    expect_match(text, paste0("was set aside in ", dirname(file), ": earlier_", basename(file)), fixed = TRUE)
    expect_identical(readLines(asideNames(file, 1L)), "made by 0.4.1.2")
})

test_that("two files to set aside, the second not renamable: what was renamed and what was not are both named", {
    root <- withr::local_tempdir()
    files <- file.path(root, c("lipidomics_a_final_s4.RDS", "lipidomics_b_final_s4.RDS"))
    for (file in files) writeLines("x", file)
    calls <- 0L
    testthat::local_mocked_bindings(file.rename = function(from, to) {
        calls <<- calls + 1L
        calls == 1L && base::file.copy(from, to) && base::file.remove(from)
    }, .package = "base")
    error <- tryCatch(workflowSummarySetOlderAside(files), integration_input_invalid = function(e) e)
    message <- conditionMessage(error)
    expect_match(message, "not set aside, still under the old name: lipidomics_b_final_s4.RDS", fixed = TRUE)
    expect_match(message, "was set aside in", fixed = TRUE)
    expect_match(message, ": earlier_lipidomics_a_final_s4.RDS", fixed = TRUE)
})

# A writer that leaves part of the file beside the folder and then stops.
halfWrite <- function(omic) {
    config <- failingWrite(omic)
    config$integration$write <- function(workflowData, path, object = NULL, sourceDir = NULL, saveRDSFn = saveRDS) {
        writeLines("half", path)
        stop("made-up failure while writing")
    }
    config
}

for (omic in c("lipidomics", "metabolomics")) local({
    omic <- omic
    class <- c(lipidomics = "lipid", metabolomics = "metab")[[omic]]
    test_that(paste("a Save that stops halfway takes its half-written file with it:", omic), {
        skip_if_not(workflowOwnerCapable())
        root <- withr::local_tempdir()
        seen <- k194Notes()
        q <- k207Normalised(file.path(root, "a"), class, da = TRUE)
        dirs <- k207Dirs(file.path(root, "p"), omic)
        folder <- k207IntegrationDir(dirs[[omic]])
        half <- file.path(folder, paste0(omic, "_later_final_s4.RDS"))
        page <- pageSave(q$fx$workflow, omic, dirs, halfWrite(omic))
        expectFailedPage(page, "made-up failure while writing", omic)
        expect_false(file.exists(half))
        expect_identical(list.files(folder, all.files = TRUE, pattern = "unfinished|^earlier_"), character())
        # the application stopped while writing: the next Save sets the file aside, never deletes it, and says so
        dir.create(folder, showWarnings = FALSE, recursive = TRUE)
        unlink(file.path(folder, omic), recursive = TRUE)
        writeLines("half", half)
        file.create(workflowSummaryUnfinishedMark(half))
        page <- pageSave(q$fx$workflow, omic, dirs)
        aside <- file.path(folder, paste0("earlier_", basename(half)))
        expect_identical(readLines(aside), "half")
        expect_false(file.exists(workflowSummaryUnfinishedMark(half)))
        expect_match(page$session_summary, paste0("A Save stopped while writing ", basename(aside), ", which may be incomplete."),
            fixed = TRUE, info = page$session_summary)
    })
    test_that(paste("a Save of an analysis that cannot have the files names none as its own:", omic), {
        skip_if_not(workflowOwnerCapable())
        root <- withr::local_tempdir()
        seen <- k194Notes()
        q <- k207Normalised(file.path(root, "a"), class, da = TRUE)
        dirs <- k207Dirs(file.path(root, "p"), omic)
        page <- pageSave(q$fx$workflow, omic, dirs)
        testthat::local_mocked_bindings(omicsSummaryInputRefusal = function(...) "made-up reason.")
        pageSave(q$fx$workflow, omic, dirs, output = page)
        expect_match(page$session_summary,
            "Integration file: not written: made-up reason. Files from an earlier Save are unchanged.", fixed = TRUE,
            info = page$session_summary)
        expect_false(grepl("_final_s4", page$session_summary, fixed = TRUE))
    })
})

test_that("the page says that a Save is running, and a stopped analysis engine in plain words", {
    testthat::local_mocked_bindings(renderText = function(expr, ...) expr, .package = "shiny")
    testthat::local_mocked_bindings(saveWorkflowSummaryParameters = function(...) NULL)
    output <- new.env()
    omicSummarySave(output, new.env(), "later", "", list(), "lipidomics", list(), list())
    expect_identical(output$session_summary, "This Save is running. Its result replaces this line when it ends.")
    expect_identical(workflowSummaryFailureSentence(simpleError("managed action ended: worker_failed")),
        "The analysis engine stopped before the Save had finished.")
})

# The publication of a finished export fails; the second press only finishes that first Save (`k228RetryRunner`).
for (omic in c("lipidomics", "metabolomics")) local({
    omic <- omic
    class <- c(lipidomics = "lipid", metabolomics = "metab")[[omic]]
    test_that(paste("a second press that only finishes an earlier Save names no file that is not there:", omic), {
        skip_if_not(workflowOwnerCapable())
        root <- withr::local_tempdir()
        seen <- k194Notes()
        q <- k207Normalised(file.path(root, "a"), class, da = TRUE)
        dirs <- k207Dirs(file.path(root, "p"), omic)
        top <- k207IntegrationDir(dirs[[omic]])
        file <- file.path(top, paste0(omic, "_later_final_s4.RDS"))
        runner <- k228RetryRunner(function() {
            writeLines("whole", file)
            writeOmicsIntegrationInput(kit172Binding(class), q$fx$workflow$state_manager, file.path(top, omic))
        }, "done")
        testthat::local_mocked_bindings(renderText = function(expr, ...) expr, .package = "shiny")
        testthat::local_mocked_bindings(omicSummaryNotify = function(...) NULL,
            workflowOmicsManagedActions = function(omic_type) runner)
        output <- new.env()
        press <- function() kit172Quiet(utils::capture.output(shiny::isolate(omicSummarySave(output, new.env(), "later", "",
            dirs, omic, q$fx$workflow, omicGuiConfig(omic)$summary))))
        press()
        expectFailedPage(output, "publication pending", omic)
        expect_true(file.exists(file), info = "the finished file of the worker stays")
        press()
        expect_false(file.exists(file))
        expect_match(output$session_summary, "Integration file: not written. Press 'Save Workflow Arguments' once more.",
            fixed = TRUE, info = output$session_summary)
        # the third press writes it
        runner <- NULL
        press()
        expect_match(output$session_summary, basename(file), fixed = TRUE)
        expect_true(file.exists(k228Manifest(file.path(top, omic))))
    })
})

test_that("a set-aside that fails leaves the folder where it was", {
    root <- withr::local_tempdir()
    dirs <- k207Dirs(root, "lipidomics")
    file <- olderFile(dirs, "lipidomics")
    folder <- k228Folder(dirs, "lipidomics")
    dir.create(folder)
    testthat::local_mocked_bindings(workflowSummarySetOlderAside = function(files) abortIntegrationInput("made-up refusal"))
    expect_error(removeOmicIntegrationInput(dirname(file), "lipidomics"), class = "integration_input_invalid")
    expect_true(dir.exists(folder))
    expect_true(file.exists(file))
})

test_that("the card never keeps \"Saved for integration\" from an earlier Save once a later one did not finish", {
    testthat::local_mocked_bindings(renderText = function(expr, ...) expr, .package = "shiny")
    testthat::local_mocked_bindings(saveWorkflowSummaryParameters = function(config, workflowData, projectDirs, omicType,
        label, description, notify, done, failed) failed(simpleError("made-up failure")), omicSummaryNotify = function(...) NULL)
    marks <- shiny::reactiveValues(generation = 0L, integration_written = TRUE)
    values <- new.env()
    attr(values, "marks") <- marks
    output <- new.env()
    shiny::isolate(omicSummarySave(output, values, "later", "", list(), "lipidomics", list(), list()))
    expect_null(shiny::isolate(marks$integration_written))
    expect_identical(shiny::isolate(marks$refused$text), "This Save did not finish: made-up failure")
})

# The finished table is written but there is no input to write (the writer's source is NULL): pressing again cannot help.
for (omic in c("lipidomics", "metabolomics")) local({
    omic <- omic
    class <- c(lipidomics = "lipid", metabolomics = "metab")[[omic]]
    test_that(paste("a file with no input beside it gets a reason and no copies on later presses:", omic), {
        skip_if_not(workflowOwnerCapable())
        root <- withr::local_tempdir()
        seen <- k194Notes()
        q <- k207Normalised(file.path(root, "a"), class, da = TRUE)
        dirs <- k207Dirs(file.path(root, "p"), omic)
        top <- k207IntegrationDir(dirs[[omic]])
        testthat::local_mocked_bindings(omicsIntegrationInputSource = function(...) NULL)
        page <- new.env()
        for (press in 1:3) page <- pageSave(q$fx$workflow, omic, dirs, output = page)
        expect_match(page$session_summary, "_final_s4.RDS. The Integration page cannot use it", fixed = TRUE,
            info = page$session_summary)
        expect_false(grepl("once more", page$session_summary, fixed = TRUE))
        expect_length(list.files(top, "^earlier_"), 0L)
        # a removal by another route keeps it too
        removeOmicIntegrationInput(top, omic)
        expect_length(list.files(top, paste0("^", omic, "_later_final_s4")), 1L)
        expect_length(list.files(top, "^earlier_"), 0L)
    })
})
