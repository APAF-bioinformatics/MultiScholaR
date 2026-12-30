# The Summary and report page on the shared page parts: the numbered parts, the bar, and what the next line says.
library(testthat)

summaryOmics <- c("proteomics", "lipidomics", "metabolomics", "transcriptomics")
summaryDaKey <- function(omic) if (omic == "proteomics") "differential_expression" else "differential_analysis"
summaryRoute <- function(omic) if (omic == "proteomics") "DIA" else toupper(omic)

summaryStatus <- function(omic, da = TRUE) {
    keys <- vapply(omicPageTabs(omic), `[[`, character(1), "status_key")
    status <- stats::setNames(as.list(rep("complete", length(keys))), keys)
    status[["session_summary"]] <- "pending"
    if (!da) status[[summaryDaKey(omic)]] <- "pending"
    if ("enrichment_analysis" %in% keys) status[["enrichment_analysis"]] <- "pending"
    status
}

# The step list's state for the Summary step, as the shell draws it.
summaryRow <- function(omic, workflow) {
    shiny::isolate({
        states <- omicFactStates(omic, omicSavedFacts(workflow))
        states$state[states$key == "session_summary"]
    })
}

# What the shell says on the Summary page, from the state the page handed over.
summaryLine <- function(omic, workflow) {
    shiny::isolate({
        facts <- omicSavedFacts(workflow)
        page <- workflow$page_states$session_summary
        omicWorkflowNextLine(omic, summaryRoute(omic), "session_summary", facts, omicFactStates(omic, facts), page)
    })
}

summaryServer <- function(omic, config) {
    function(input, output, session, ...) {
        mod_omic_summary_server("s", session$userData$dirs, omic, "demo", session$userData$workflow, config)
    }
}

runSummary <- function(omic, da, code) {
    root <- withr::local_tempdir()
    paths <- list(base_dir = root, source_dir = file.path(root, "scripts"), results_summary_dir = file.path(root, "sum"),
        integration_dir = file.path(root, "integration"), da_output_dir = file.path(root, "da"))
    for (folder in paths[-1L]) dir.create(folder, showWarnings = FALSE)
    workflow <- shiny::reactiveValues(tab_status = summaryStatus(omic, da), state_update_trigger = 0,
        contrasts_tbl = data.frame(contrasts = "b-a"))
    config <- omicGuiConfig(omic)$summary
    config$export_steps <- list()
    reference <- new.env()
    reference$da <- "first"
    testthat::local_mocked_bindings(
        omicSummaryDaReference = function(workflowData) reference$da,
        saveWorkflowSummaryParameters = function(config, workflowData, projectDirs, omicType, label, description, notify,
                                                 done, failed, ...) {
            done(list(studyParamsFile = file.path(paths$source_dir, "study_parameters.txt"), integrationFile = "x.rds",
                integrationWritten = !isFALSE(reference$written)))
        },
        copyWorkflowSummaryResults = function(...) {
            writeLines("a", file.path(paths$results_summary_dir, "table.tsv"))
            list(required = list(), optional = list(), failed = list(), error = NULL)
        },
        renderWorkflowSummaryReport = function(...) {
            path <- file.path(paths$results_summary_dir, "report.docx")
            writeLines("r", path)
            list(path = path)
        },
        workflowSummaryTemplateStatus = function(...) {
            "[WARNING] The report template is not in your project yet; it will be added when you create the report."
        })
    shiny::testServer(function(input, output, session) {
        runOmicSummaryServer(input, output, session,
            stats::setNames(list(paths), omic), omic, "demo", workflow, config)
    }, {
        session$setInputs(experiment_label = "demo", description = "")
        session$flushReact()
        code(session, output, workflow, reference, paths)
    })
}

test_that("each button has one sentence, and at most the numbered ones stand in the bar", {
    for (omic in summaryOmics) {
        html <- as.character(mod_omic_summary_ui("s", omicGuiConfig(omic)$summary))
        count <- function(pattern) lengths(regmatches(html, gregexpr(pattern, html, fixed = TRUE)))
        for (id in c("save_workflow_args", "copy_to_publication", "generate_report", "export_session_state")) {
            expect_identical(count(sprintf("id=\"s-%s\"", id)), 1L, info = paste(omic, id))
            expect_identical(count(sprintf("data-omic-why=\"s-%s\"", id)), 1L, info = paste(omic, id))
        }
        expect_identical(count("class=\"omic-bar\""), 1L, info = omic)
        expect_identical(count("id=\"s-download_report\""), 1L, info = omic)
        expect_false(grepl("btn-primary|btn-success|btn-info|btn-warning", html), info = omic)
    }
})

test_that("in each state the next line and the step list name the same step, for every omic", {
    for (omic in summaryOmics) {
        runSummary(omic, da = TRUE, function(session, output, workflow, reference, paths) {
            page <- function() shiny::isolate(workflow$page_states$session_summary)
            expect_identical(page()$state, "ready", info = omic)
            expect_identical(summaryLine(omic, workflow)$text, "Next, step 1 of 3: press Save Workflow Arguments.")
            expect_identical(output$template_status, "The report template is added to your project when you make the report.")
            expect_match(output$generate_report_why, "Do part 2 first", fixed = TRUE)
            expect_identical(output$save_workflow_args_why, "")

            session$setInputs(save_workflow_args = 1)
            expect_identical(page()$state, "collect", info = omic)
            expect_identical(summaryLine(omic, workflow)$text, "Next, step 2 of 3: press Copy to Publication Directory.")
            expect_match(as.character(output$part_save$html), "Settings saved. Analysis record:", fixed = TRUE)

            session$setInputs(copy_to_publication = 1)
            expect_identical(page()$state, "report", info = omic)
            expect_identical(summaryLine(omic, workflow)$text, "Next, step 3 of 3: press Generate Report.")
            expect_match(output$copy_status, "Copied 1 file to ", fixed = TRUE)
            expect_identical(output$generate_report_why, "")

            session$setInputs(generate_report = 1)
            expect_identical(page()$state, "done", info = omic)
            expect_match(summaryLine(omic, workflow)$text, paths$results_summary_dir, fixed = TRUE)
            expect_match(as.character(output$part_report$html), "Report created: ", fixed = TRUE)
            expect_identical(output$template_status, "")

            # a differential analysis run again: what was copied is out of date
            reference$da <- "second"
            workflow$state_update_trigger <- 1
            session$flushReact()
            expect_match(as.character(output$part_copy$html), "Out of date", fixed = TRUE)
            expect_match(as.character(output$part_report$html), "Out of date", fixed = TRUE)
            expect_identical(page()$state, "collect", info = omic)
            expect_match(as.character(output$bar_status$html), "Collect the results again", fixed = TRUE)
            expect_match(output$generate_report_why, "changed since the copy", fixed = TRUE)
        })
    }
})

test_that("without a differential analysis the line sends there first, and a save goes on without it", {
    for (omic in summaryOmics) {
        runSummary(omic, da = FALSE, function(session, output, workflow, reference, paths) {
            page <- function() shiny::isolate(workflow$page_states$session_summary)
            expect_identical(page()$state, "not_ready", info = omic)
            expect_identical(page()$button, "Save Workflow Arguments", info = omic)
            expect_match(summaryLine(omic, workflow)$text, "and run it. Without it the report", fixed = TRUE)
            session$setInputs(save_workflow_args = 1)
            expect_identical(summaryLine(omic, workflow)$text, "Next, step 2 of 3: press Copy to Publication Directory.")
            session$setInputs(copy_to_publication = 1, generate_report = 1)
            expect_match(as.character(output$part_report$html), "Report made without differential results.", fixed = TRUE)
        })
    }
})

test_that("an empty label turns the buttons off with the reason, and a refusal stays in the bar", {
    runSummary("lipidomics", da = TRUE, function(session, output, workflow, reference, paths) {
        session$setInputs(experiment_label = "")
        expect_identical(output$download_report_why, "")
        expect_match(output$save_workflow_args_why, "Save Workflow Arguments is off. Enter an experiment label", fixed = TRUE)
        expect_match(output$export_session_state_why, "Enter an experiment label", fixed = TRUE)
        session$setInputs(experiment_label = "demo", enable_github = TRUE)
        expect_match(output$push_to_github_why, "Make the report first", fixed = TRUE)
        testthat::local_mocked_bindings(copyWorkflowSummaryResults = function(...) list(error = "the disk is full"))
        session$setInputs(copy_to_publication = 1)
        expect_match(as.character(output$bar_status$html), "The results were not copied: the disk is full", fixed = TRUE)
    })
})

test_that("a report from an earlier session is not shown as done", {
    runSummary("lipidomics", da = TRUE, function(session, output, workflow, reference, paths) {
        dir.create(paths$results_summary_dir, recursive = TRUE, showWarnings = FALSE)
        file.create(file.path(paths$results_summary_dir, "earlier.docx"))
        workflow$state_update_trigger <- Sys.time() # an opened project tells the page to look again
        session$setInputs(experiment_label = "demo")
        card <- as.character(output$part_report$html)
        expect_match(card, "Not done in this session", fixed = TRUE)
        expect_match(card, "A report from an earlier session is in the folder.", fixed = TRUE)
        expect_false(grepl(">Done<", card, fixed = TRUE))
    })
})

test_that("the note on older files that were moved stays on the page", {
    runSummary("lipidomics", da = TRUE, function(session, output, workflow, reference, paths) {
        testthat::local_mocked_bindings(setAsideWorkflowDaFiles = function(...) list(count = 2L, folder = "/moved/here"),
            omicSummaryNotify = function(...) NULL)
        expect_true(omicSummarySetAside("a.csv", paths, "lipidomics", workflow))
        session$setInputs(experiment_label = "demo")
        expect_match(as.character(output$part_copy$html), "Moved 2 files into /moved/here.", fixed = TRUE)
    })
})

test_that("C3: an outdated optional enrichment does not hold the report back", {
    facts <- list(tab_status = summaryStatus("proteomics"), ruv = FALSE, ruv_failed = FALSE, ruv_open = FALSE,
        filter_open = FALSE, normalised = TRUE, no_samples = FALSE, comparisons = 1L,
        outdated = "enrichment_analysis")
    line <- omicNextStep("proteomics", "DIA", c(facts, list(page = "session_summary", state = "ready",
        button = "Save Workflow Arguments")))
    expect_identical(line$text, "Next, step 1 of 3: press Save Workflow Arguments. Enrichment is out of date; it is optional.")
    expect_true("outdated" %in% omicRequiredFacts("proteomics", "session_summary", list(state = "ready")))
})

test_that("older status words and the RUVIII result are said in words", {
    expect_identical(omicSummaryPlainWords("Template: Lipidomics Report [OK]"), "Template: Lipidomics Report")
    expect_identical(omicSummaryTemplateWords("Templates: DIA [OK], LFQ [missing]"), "Templates: DIA, LFQ (missing)")
    expect_identical(omicSummaryExportWords(paste0("RUVIII export complete.\nM = group\n",
        "k = 2, 18 inferred negative controls")), paste("Export written: 2 unwanted-variation factors removed,",
        "estimated from 18 control genes. Replicates used: groups of the design. Your differential expression results are unchanged."))
    expect_identical(omicSummaryStep(omicSummaryParts(TRUE, TRUE, FALSE, TRUE, FALSE, FALSE)), "copy")
})

test_that("the results-folder button is under part 3 in the installed app only", {
    for (omic in c("proteomics", "lipidomics", "metabolomics", "transcriptomics")) {
        page <- function() as.character(mod_omic_summary_ui("s", omicGuiConfig(omic)$summary))
        withr::with_envvar(c(MSR_BUNDLE = ""), expect_false(grepl("Open results folder", page(), fixed = TRUE)))
        withr::with_envvar(c(MSR_BUNDLE = "/installed/app"), {
            html <- page()
            expect_match(html, "Open results folder", fixed = TRUE)
            expect_lt(regexpr("3. Make the report", html, fixed = TRUE), regexpr("Open results folder", html, fixed = TRUE))
        })
    }
})

test_that("RNA saved before the RUVIII export is not finished until it is saved again", {
    export <- new.env()
    export$there <- FALSE
    testthat::local_mocked_bindings(trxSummaryIntegrationRequires = function(...) "trx_ruviii_export",
        omicSummaryRuviiiNeeded = function(...) !export$there)
    runSummary("transcriptomics", da = TRUE, function(session, output, workflow, reference, paths) {
        workflow$state_manager <- new.env()
        # the manifest of an earlier Save stands there throughout: only this Save's answer counts
        manifest <- file.path(paths$integration_dir, "transcriptomics", INTEGRATION_INPUT_MANIFEST)
        dir.create(dirname(manifest), recursive = TRUE, showWarnings = FALSE)
        file.create(manifest)
        reference$written <- FALSE
        session$setInputs(save_workflow_args = 1)
        expect_false(grepl("Saved for integration", as.character(output$part_save$html), fixed = TRUE))
        export$there <- TRUE
        workflow$state_update_trigger <- 1
        session$flushReact()
        session$setInputs(copy_to_publication = 1, generate_report = 1)
        expect_identical(summaryLine("transcriptomics", workflow)$text,
            "Save again: the integration file is not written yet. Press Save Workflow Arguments.")
        card <- as.character(output$part_save$html)
        expect_match(card, "Not done", fixed = TRUE)
        expect_match(card, "The integration file is not written yet: press Save again.", fixed = TRUE)
        expect_false(grepl(">Done<", card, fixed = TRUE))
        expect_false(summaryRow("transcriptomics", workflow) == "done")
        reference$written <- TRUE
        session$setInputs(save_workflow_args = 2)
        expect_identical(summaryRow("transcriptomics", workflow), "done")
        expect_match(as.character(output$part_save$html), "Saved for integration", fixed = TRUE)
        expect_match(summaryLine("transcriptomics", workflow)$text, "Finished.", fixed = TRUE)
    })
})

test_that("after an undone normalisation the next line follows the step list", {
    for (omic in summaryOmics) {
        runSummary(omic, da = TRUE, function(session, output, workflow, reference, paths) {
            session$setInputs(save_workflow_args = 1)
            status <- shiny::isolate(workflow$tab_status)
            status[["normalization"]] <- "pending"
            status[[summaryDaKey(omic)]] <- "disabled"
            workflow$tab_status <- status
            session$flushReact()
            expect_identical(shiny::isolate(workflow$page_states$session_summary$state), "not_ready", info = omic)
            expect_match(summaryLine(omic, workflow)$text, "go to Normalisation", fixed = TRUE, info = omic)
            expect_match(as.character(output$bar_status$html), "There is no final table", fixed = TRUE)
        })
    }
})

test_that("a comparison added after the run is told in one line, and copy and report stay offered", {
    testthat::local_mocked_bindings(workflowDaResultStatus = function(...) "current")
    for (omic in summaryOmics) {
        runSummary(omic, da = TRUE, function(session, output, workflow, reference, paths) {
            session$setInputs(save_workflow_args = 1)
            workflow$comparisons_tested <- shiny::isolate(workflow$contrasts_tbl)
            workflow$contrasts_tbl <- data.frame(contrasts = c("b-a", "c-a"))
            status <- shiny::isolate(workflow$tab_status)
            status[[summaryDaKey(omic)]] <- "pending"
            workflow$tab_status <- status
            session$flushReact()
            expect_match(output$comparisons_note, "The comparisons were changed after this run", fixed = TRUE)
            expect_identical(summaryLine(omic, workflow)$text, "Next, step 2 of 3: press Copy to Publication Directory.")
            session$setInputs(copy_to_publication = 1)
            expect_identical(output$generate_report_why, "", info = omic)
        })
    }
})

test_that("a reopened project says the saved analysis is not open and how to load it", {
    for (omic in summaryOmics) {
        runSummary(omic, da = TRUE, function(session, output, workflow, reference, paths) {
            writeLines("{}", file.path(paths$source_dir, "analysis_record.json"))
            keys <- names(shiny::isolate(workflow$tab_status))
            status <- stats::setNames(as.list(rep("disabled", length(keys))), keys)
            status[["setup_import"]] <- "pending"
            workflow$tab_status <- status
            session$flushReact()
            said <- "Saved in an earlier session; that analysis is not open now."
            expect_match(as.character(output$part_save$html), said, fixed = TRUE)
            expect_match(as.character(output$bar_status$html), said, fixed = TRUE)
            expect_false(grepl("changed", as.character(output$part_save$html), fixed = TRUE))
            expect_match(summaryLine(omic, workflow)$text, "press 'Load Filtered Session'", fixed = TRUE)
        })
    }
})

test_that("in every state exactly the button of the next step is filled", {
    filled <- new.env()
    testthat::local_mocked_bindings(.package = "shinyjs",
        toggleClass = function(id = NULL, class = NULL, condition = NULL, ...) filled[[id]] <- isTRUE(condition))
    runSummary("lipidomics", da = TRUE, function(session, output, workflow, reference, paths) {
        on <- function() Filter(function(id) filled[[id]], sort(ls(filled)))
        expect_identical(on(), "save_workflow_args-slot")
        session$setInputs(save_workflow_args = 1)
        expect_identical(on(), "copy_to_publication-slot")
        session$setInputs(copy_to_publication = 1)
        expect_identical(on(), "generate_report-slot")
        session$setInputs(generate_report = 1)
        expect_identical(on(), "download_report-slot")
    })
})

test_that("copied files follow the shared out-of-date rule, whatever the run's identifier says", {
    rule <- new.env()
    rule$out <- character()
    testthat::local_mocked_bindings(omicOutdated = function(...) rule$out)
    runSummary("lipidomics", da = TRUE, function(session, output, workflow, reference, paths) {
        session$setInputs(save_workflow_args = 1, copy_to_publication = 1)
        rule$out <- "copy"
        workflow$state_update_trigger <- 1
        session$flushReact()
        expect_match(as.character(output$part_copy$html), "Out of date", fixed = TRUE)
        expect_identical(shiny::isolate(workflow$page_states$session_summary$state), "collect")
    })
})

test_that("a second copy says that only the earlier report moved, and a failed report is not Finished", {
    runSummary("lipidomics", da = TRUE, function(session, output, workflow, reference, paths) {
        session$setInputs(save_workflow_args = 1, copy_to_publication = 1, generate_report = 1)
        expect_identical(summaryRow("lipidomics", workflow), "done")
        session$setInputs(copy_to_publication = 2)
        expect_false(summaryRow("lipidomics", workflow) == "done")
        bar <- as.character(output$bar_status$html)
        expect_match(bar, "Only the earlier report was moved to the backup folder.", fixed = TRUE)
        expect_false(grepl("analysis changed", bar, fixed = TRUE))
        expect_match(as.character(output$part_report$html), "Only the earlier report was moved", fixed = TRUE)
        session$setInputs(generate_report = 2)
        expect_identical(summaryRow("lipidomics", workflow), "done")
        testthat::local_mocked_bindings(renderWorkflowSummaryReport = function(..., notify) {
            notify("The report was not made: the folder cannot be written to.", "error", NULL)
            list()
        }, omicSummaryNotify = function(...) NULL)
        session$setInputs(generate_report = 3)
        bar <- as.character(output$bar_status$html)
        expect_identical(lengths(regmatches(bar, gregexpr("The report was not made", bar))), 1L)
        expect_match(bar, "Download Report gives the earlier report.", fixed = TRUE)
        expect_match(as.character(output$part_report$html), "is the earlier report.", fixed = TRUE)
        expect_identical(summaryLine("lipidomics", workflow)$text, "Next, step 3 of 3: press Generate Report.")
    })
})

test_that("an incomplete report is said to be this session's, with what is missing", {
    runSummary("lipidomics", da = TRUE, function(session, output, workflow, reference, paths) {
        session$setInputs(save_workflow_args = 1, copy_to_publication = 1)
        file <- file.path(paths$results_summary_dir, "report.docx")
        testthat::local_mocked_bindings(renderWorkflowSummaryReport = function(..., notify) {
            writeLines("r", file)
            notify(paste("The report is not complete: part of it could not be written, and the file says which.",
                "The incomplete file is", file), "error", NULL)
            list()
        }, omicSummaryNotify = function(...) NULL)
        session$setInputs(generate_report = 1)
        line <- summaryLine("lipidomics", workflow)$text
        expect_match(line, "The report just made is incomplete: its methods, results and discussion", fixed = TRUE)
        expect_false(grepl("earlier session", line, fixed = TRUE))
        card <- as.character(output$part_report$html)
        expect_match(card, ">Incomplete<", fixed = TRUE)
        expect_false(grepl("earlier session", card, fixed = TRUE))
        expect_false(grepl("The report was not made. The report is not complete",
            as.character(output$bar_status$html), fixed = TRUE))
        expect_false(grepl("The report just made is incomplete", card, fixed = TRUE)) # the message below says it
        expect_match(card, "The report is not complete", fixed = TRUE)
    })
})

test_that("a copy that works after a refused one leaves no word of the refused copy on the report", {
    runSummary("lipidomics", da = TRUE, function(session, output, workflow, reference, paths) {
        session$setInputs(save_workflow_args = 1, copy_to_publication = 1, generate_report = 1)
        working <- copyWorkflowSummaryResults
        testthat::local_mocked_bindings(copyWorkflowSummaryResults = function(...) list(error = "the disk is full"))
        session$setInputs(copy_to_publication = 2)
        expect_match(as.character(output$part_report$html), "The copy after it did not finish", fixed = TRUE)
        testthat::local_mocked_bindings(copyWorkflowSummaryResults = working)
        session$setInputs(copy_to_publication = 3)
        expect_match(as.character(output$part_report$html), "Only the earlier report was moved", fixed = TRUE)
        expect_match(as.character(output$bar_status$html), "Only the earlier report was moved", fixed = TRUE)
    })
})

test_that("a refused copy with nothing changed is told as that, on the card and the bar", {
    runSummary("lipidomics", da = TRUE, function(session, output, workflow, reference, paths) {
        session$setInputs(save_workflow_args = 1, copy_to_publication = 1)
        testthat::local_mocked_bindings(copyWorkflowSummaryResults = function(...) list(error = "the disk is full"))
        session$setInputs(copy_to_publication = 2)
        card <- as.character(output$part_copy$html)
        expect_match(card, "The last copy did not finish.", fixed = TRUE)
        expect_false(grepl("before the analysis changed", card, fixed = TRUE))
        status <- shiny::isolate(workflow$tab_status)
        status[["enrichment_analysis"]] <- "complete"
        workflow$tab_status <- status
        session$flushReact()
        expect_match(as.character(output$bar_status$html), "The last copy did not finish.", fixed = TRUE)
    })
})

test_that("after a comparison is added, the bar and the card of the report give one cause", {
    testthat::local_mocked_bindings(workflowDaResultStatus = function(...) "current")
    rule <- new.env()
    rule$out <- character()
    testthat::local_mocked_bindings(omicOutdated = function(...) rule$out)
    runSummary("lipidomics", da = TRUE, function(session, output, workflow, reference, paths) {
        session$setInputs(save_workflow_args = 1, copy_to_publication = 1, generate_report = 1)
        workflow$comparisons_tested <- shiny::isolate(workflow$contrasts_tbl)
        workflow$contrasts_tbl <- data.frame(contrasts = c("b-a", "c-a"))
        status <- shiny::isolate(workflow$tab_status)
        status[[summaryDaKey("lipidomics")]] <- "pending"
        workflow$tab_status <- status
        rule$out <- "report"
        workflow$state_update_trigger <- 1
        session$flushReact()
        expect_match(as.character(output$bar_status$html), "comparisons were changed after the report", fixed = TRUE)
        expect_match(as.character(output$part_report$html), "before the comparisons changed", fixed = TRUE)
        # the copy that follows moves the report: both say that
        rule$out <- "report"
        session$setInputs(copy_to_publication = 2)
        expect_match(as.character(output$bar_status$html), "Only the earlier report was moved", fixed = TRUE)
        expect_match(as.character(output$part_report$html), "Only the earlier report was moved", fixed = TRUE)
    })
})

test_that("after Escape the page no longer speaks of the window", {
    runSummary("lipidomics", da = TRUE, function(session, output, workflow, reference, paths) {
        testthat::local_mocked_bindings(copyWorkflowSummaryResults = function(...) list(
            error = "Older files. The dialog lists it and can move it into a folder of its own in this project.",
            unmade = "a.csv"))
        session$setInputs(save_workflow_args = 1, copy_to_publication = 1)
        session$setInputs(set_aside_cancel = 1)
        expect_match(output$copy_status, "Nothing was moved.", fixed = TRUE)
        for (text in list(output$copy_status, as.character(output$part_copy$html), as.character(output$bar_status$html))) {
            expect_false(grepl("dialog", text, fixed = TRUE))
        }
    })
})

test_that("a Save that is out of date does not count as going on without differential results", {
    rule <- new.env()
    rule$out <- character()
    testthat::local_mocked_bindings(omicOutdated = function(...) rule$out)
    runSummary("lipidomics", da = FALSE, function(session, output, workflow, reference, paths) {
        session$setInputs(save_workflow_args = 1)
        expect_identical(shiny::isolate(workflow$page_states$session_summary$state), "collect")
        rule$out <- "save"
        workflow$state_update_trigger <- 1
        session$flushReact()
        expect_identical(shiny::isolate(workflow$page_states$session_summary$state), "not_ready")
        expect_match(summaryLine("lipidomics", workflow)$text, "and run it.", fixed = TRUE)
    })
})

test_that("a refusal does not stay in the bar after a later step has run", {
    runSummary("lipidomics", da = TRUE, function(session, output, workflow, reference, paths) {
        testthat::local_mocked_bindings(copyWorkflowSummaryResults = function(...) list(error = "the disk is full"))
        session$setInputs(save_workflow_args = 1, copy_to_publication = 1)
        expect_match(as.character(output$bar_status$html), "the disk is full", fixed = TRUE)
        status <- shiny::isolate(workflow$tab_status)
        status[["enrichment_analysis"]] <- "complete"
        workflow$tab_status <- status
        session$flushReact()
        expect_false(grepl("the disk is full", as.character(output$bar_status$html), fixed = TRUE))
    })
})

test_that("after a report press that made nothing, the template line is read again", {
    runSummary("lipidomics", da = TRUE, function(session, output, workflow, reference, paths) {
        session$setInputs(save_workflow_args = 1, copy_to_publication = 1)
        expect_match(output$template_status, "is added to your project", fixed = TRUE)
        added <- new.env()
        testthat::local_mocked_bindings(renderWorkflowSummaryReport = function(..., notify) {
            added$template <- TRUE # the press adds the template, then fails
            notify("The report was not made: the folder cannot be written to.", "error", NULL)
            list()
        }, workflowSummaryTemplateStatus = function(...) if (isTRUE(added$template)) "Report template: in your project." else
            "The report template is not in your project yet; it will be added when you create the report.",
            omicSummaryNotify = function(...) NULL)
        session$setInputs(generate_report = 1)
        expect_identical(output$template_status, "Report template: in your project.")
    })
})

test_that("a new enrichment since the report is not told as only a moved file", {
    present <- new.env()
    present$enrichment <- "first"
    testthat::local_mocked_bindings(omicResultIdentity = function(workflowData) list(record = "a",
        enrichment = present$enrichment, comparisons = "b-a"))
    runSummary("lipidomics", da = TRUE, function(session, output, workflow, reference, paths) {
        session$setInputs(save_workflow_args = 1, copy_to_publication = 1, generate_report = 1)
        present$enrichment <- "second"
        workflow$state_update_trigger <- 1
        session$setInputs(copy_to_publication = 2)
        expect_false(grepl("Only the earlier report", as.character(output$bar_status$html), fixed = TRUE))
        expect_false(grepl("Only the earlier report", as.character(output$part_report$html), fixed = TRUE))
    })
})

test_that("the earlier report is offered in the bar only while its file is there as it was made", {
    runSummary("lipidomics", da = TRUE, function(session, output, workflow, reference, paths) {
        session$setInputs(save_workflow_args = 1, copy_to_publication = 1, generate_report = 1)
        unlink(file.path(paths$results_summary_dir, "report.docx"))
        testthat::local_mocked_bindings(renderWorkflowSummaryReport = function(..., notify) {
            notify("The report was not made: the folder cannot be written to.", "error", NULL)
            list()
        }, omicSummaryNotify = function(...) NULL)
        session$setInputs(generate_report = 2)
        bar <- as.character(output$bar_status$html)
        expect_match(bar, "The report was not made", fixed = TRUE)
        expect_false(grepl("Download Report gives", bar, fixed = TRUE))
    })
})

test_that("Go on without it takes the note on moved files away, as a press of Copy does", {
    testthat::local_mocked_bindings(omicSummaryAsksWithoutDa = function(...) TRUE,
        omicSummaryAskWithoutDa = function(session, copied, action, omicType) copied$without_da <- action)
    runSummary("lipidomics", da = FALSE, function(session, output, workflow, reference, paths) {
        workflow$summary_moved <- list(omic = "lipidomics", text = "Moved 2 files.")
        session$setInputs(copy_to_publication = 1)
        expect_false(is.null(shiny::isolate(workflow$summary_moved)))
        session$setInputs(without_da_go = 1)
        expect_null(shiny::isolate(workflow$summary_moved))
    })
})

test_that("an empty label is said once in the bar", {
    shown <- new.env()
    testthat::local_mocked_bindings(.package = "shinyjs", toggle = function(id, ..., condition) shown[[id]] <- condition)
    runSummary("lipidomics", da = TRUE, function(session, output, workflow, reference, paths) {
        session$setInputs(experiment_label = "")
        session$flushReact()
        expect_match(output$save_workflow_args_why, "Enter an experiment label", fixed = TRUE)
        expect_false(shown$copy_to_publication_why)
        expect_false(shown$generate_report_why)
        session$setInputs(experiment_label = "demo")
        session$flushReact()
        expect_true(shown$copy_to_publication_why)
        expect_true(shown$generate_report_why)
    })
})

test_that("the comparisons table stays in the copy when it cannot be read whether an analysis was run", {
    testthat::local_mocked_bindings(withWorkflowStateScope = function(manager, code) code())
    expect_true(workflowSummaryNothingTested(list(.context = list(snapshot = list(da_results = NULL)))))
    testthat::local_mocked_bindings(withWorkflowStateScope = function(manager, code) stop("the store cannot be read"))
    expect_false(workflowSummaryNothingTested(list()))
})
