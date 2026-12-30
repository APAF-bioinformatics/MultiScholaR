# The states the Import, Sample matching and Model pages report to the step list and the next line: an omic saved again
# after the import, a match that is refused, a training that failed, a setting changed after training and a training
# that is running.
library(testthat)

local({
    for (e in parse(testthat::test_path("test-integration-gui.R"))) {
        if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, parent.frame(2L))
    }
})

intStateLine <- function(bus, key) {
    shell <- integrationGuiConfig()$shell
    keys <- vapply(shell$tabs, `[[`, character(1), "status_key")
    frame <- shiny::isolate(integrationFrameValues("test", list(results_dir = "results"), bus,
        shell$tabs[[match(key, keys)]]$value, shell))
    list(line = paste(frame$next_step$text, collapse = " "), word = frame$states$state[[match(key, keys)]])
}
intStatePage <- function(bus, key) shiny::isolate(bus$page_states[[key]])
intStateOff <- function(value) length(value) == 1L && !is.null(value) && nzchar(value)

test_that("an omic saved again after the import: Import is on, the page is not done and importing again works", {
    project <- intGuiSmallProject()
    bus <- intGuiImported(project$paths)
    first <- shiny::isolate(bus$integration_import)
    cat("\n", file = file.path(project$paths$integration_dir, "proteomics", "integration_input.json"), append = TRUE)
    shiny::testServer(mod_integration_import_server, args = list(workflow_data = bus, paths = project$paths), {
        session$flushReact()
        session$setInputs(views = first$views)
        expect_identical(bus$integration_scan$omics$status[bus$integration_scan$omics$omic == "proteomics"], "changed")
        expect_false(intStateOff(output$import_why))
        expect_identical(intStatePage(bus, "integration_import")$state, "ready")
        expect_true("integration_import" %in% integrationOutdatedSteps(bus))
        expect_match(output$bar_status$html, integrationLayoutTexts()[["import_bar_saved_again"]], fixed = TRUE)
        session$setInputs(import = 1)
        session$flushReact()
        expect_identical(intStatePage(bus, "integration_import")$state, "done")
        expect_false("integration_import" %in% integrationOutdatedSteps(bus))
    })
})

test_that("with one omic ready the Import button is off and says so with the count", {
    project <- intGuiSmallProject()
    unlink(file.path(project$paths$integration_dir, "proteomics"), recursive = TRUE)
    bus <- intGuiBus()
    shiny::testServer(mod_integration_import_server, args = list(workflow_data = bus, paths = project$paths), {
        session$flushReact()
        expect_match(output$import_why, sprintf(integrationLayoutTexts()[["import_off_omics"]], 1L), fixed = TRUE)
        expect_identical(intStatePage(bus, "integration_import")$state, "not_ready")
    })
})

test_that("a match refused for another reason than no shared sample does not ask for the button that is off", {
    project <- intGuiSmallProject()
    bus <- intGuiImported(project$paths)
    testthat::local_mocked_bindings(.package = "MultiScholaR", integrationAlignmentPreview = function(...) {
        integrationRefuse("biological sample A_1 has more than one group across the omics", "integration_group_conflict")
    })
    shiny::testServer(mod_integration_alignment_server, args = list(workflow_data = bus, paths = project$paths), {
        session$flushReact()
        page <- intStatePage(bus, "integration_alignment")
        expect_identical(c(page$state, page$variant), c("refused", "input"))
        expect_true(intStateOff(output$confirm_why))
        line <- intStateLine(bus, "integration_alignment")$line
        expect_match(line, "correct the input", fixed = TRUE)
        expect_false(grepl(integrationGuiTexts()[["confirm_button"]], line, fixed = TRUE))
    })
})

test_that("the Model page: after a failed training and after a changed setting it neither is done nor claims the standard settings", {
    project <- intGuiSmallProject()
    bus <- intGuiConfirmed(project$paths)
    state <- new.env(parent = emptyenv())
    state$fail <- TRUE
    trainer <- function(views, options) {
        if (state$fail) stop("the trainer stopped")
        intGuiTrainer()(views, options)
    }
    shiny::testServer(mod_integration_model_server, args = list(workflow_data = bus, paths = project$paths,
        probe = intGuiAvailable, trainer = trainer, withProgressFn = intGuiNoProgress), {
        session$flushReact()
        expect_match(intStateLine(bus, "integration_model")$line, "standard values are filled in", fixed = TRUE)
        session$setInputs(run = 1)
        session$flushReact()
        expect_identical(intStatePage(bus, "integration_model")$variant, "own")
        expect_false(grepl("standard values are filled in", intStateLine(bus, "integration_model")$line, fixed = TRUE))
        state$fail <- FALSE
        session$setInputs(run = 2)
        session$flushReact()
        expect_identical(intStatePage(bus, "integration_model")$state, "done")
        expect_identical(intStateLine(bus, "integration_model")$word, "done")
        session$setInputs(param_num_factors = 3)
        session$flushReact()
        page <- intStatePage(bus, "integration_model")
        expect_identical(c(page$state, page$variant), c("ready", "changed"))
        expect_false(identical(intStateLine(bus, "integration_model")$word, "done"))
        expect_match(intStateLine(bus, "integration_model")$line, "settings have changed", fixed = TRUE)
    })
})

test_that("while a model trains, the finished later steps are not done, and the Train button carries the line shown", {
    status <- list(integration_import = "complete", integration_alignment = "complete", integration_model = "complete",
        integration_results = "complete", integration_enrichment = "complete", integration_record = "complete")
    bus <- list(tab_status = status, integration_training = TRUE, integration_enrichment = list(), integration_record = list())
    expect_setequal(shiny::isolate(integrationOutdatedSteps(bus)),
        c("integration_model", "integration_results", "integration_enrichment", "integration_record"))
    html <- paste(as.character(htmltools::renderTags(mod_integration_model_ui("m"))$html), collapse = "")
    expect_match(html, "Please wait", fixed = TRUE)
    expect_match(html, integrationLayoutTexts()[["model_bar_training"]], fixed = TRUE)
})
