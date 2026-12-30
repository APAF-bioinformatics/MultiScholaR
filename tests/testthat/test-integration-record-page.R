# What the tabs say and do with the record (UX repairs). Setup: helper-integration-record.R.

test_that("UX G1-23: a changed sample table says so on Model, Results and Record and opens those steps again", {
    testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
    project <- intRecProject()
    journey <- intRecJourney(project)
    bus <- journey$bus
    texts <- integrationGuiTexts()
    stale <- sprintf(texts[["model_stale"]], texts[["run_button"]])
    before <- shiny::isolate(bus$tab_status)
    confirmed <- shiny::isolate(bus$integration_alignment)
    model <- shiny::isolate(bus$integration_model)
    changed <- confirmed
    changed$samples$group[[1L]] <- "other"
    bus$integration_alignment <- changed
    integrationMarkStaleModel(bus)
    status <- shiny::isolate(bus$tab_status)
    expect_identical(status$integration_model, "pending")
    expect_identical(status$integration_results, "pending")
    expect_identical(status$integration_record, "disabled")
    shiny::testServer(mod_integration_record_server, args = list(workflow_data = bus, paths = project$paths), {
        session$flushReact()
        expect_match(gsub("&#39;", "'", output$record_status$html), stale, fixed = TRUE)
    })
    shiny::testServer(mod_integration_results_server, args = list(workflow_data = bus, paths = project$paths), {
        session$flushReact()
        expect_match(gsub("&#39;", "'", output$results_status$html), stale, fixed = TRUE)
        # Saving the earlier table's results does not tick the step.
        session$setInputs(save = 1)
        expect_identical(bus$tab_status$integration_results, "pending")
    })
    # The table as the model has it gives the steps back.
    bus$integration_alignment <- confirmed
    integrationMarkStaleModel(bus)
    expect_false(shiny::isolate(bus$integration_model_stale))
    expect_identical(shiny::isolate(bus$tab_status)$integration_model, before$integration_model)
    expect_identical(shiny::isolate(bus$integration_model), model)
})

# UX review G1-24: the note on a factor that follows the overall level does not turn round with the factors shown.
test_that("UX G1-24: the advisories are the same whatever factors are shown, on the tab and in the record", {
    testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
    project <- intRecProject()
    warned <- paste("WARNING: Factor(s) 1, 2, 3 are strongly correlated with the average expression of features for",
        "at least one of your omics.")
    journey <- intRecJourney(project, trainer = intRecTrainer(messages = warned))
    manager <- journey$manager
    model <- shiny::isolate(journey$bus$integration_model)
    value <- withWorkflowStateScope(manager, function() hydrateSavedWorkflowEntity(manager$.context$store, model$reference)$value)
    object <- integrationImportedObject(manager)
    results <- function(parameters) integrationResults(value, object, parameters, manager = manager,
        model_parameters = model$parameters)
    every <- results(list())
    expect_true("overall_level_group" %in% vapply(every$advisories, `[[`, "", "kind"))
    for (factor in every$factors) {
        one <- results(list(factors_shown = factor))
        expect_identical(one$advisories, every$advisories, info = factor)
        expect_identical(one$association, every$association[every$association$factor == factor, ], ignore_attr = TRUE)
    }
    # Saved with one factor shown, the record words the note from every factor.
    last <- results(list(factors_shown = every$factors[[length(every$factors)]]))
    integrationSaveResults(manager, model$reference, last, project$paths)
    export <- manager$.context$snapshot$exports[[INTEGRATION_MODEL_OPERATION]]
    expect_identical(export$results$advisory_association$factor, every$factors)
    record <- buildWorkflowAnalysisRecord(manager, Sys.time())
    analysis <- integrationRecordAnalysisOf(record)
    expect_false("advisory_association" %in% names(analysis$integration$results))
    expect_true("overall_level_group" %in% vapply(analysis$integration$advisories, `[[`, "", "kind"))
})

# UX review G1-25: a record is not written, and not called saved, while the model's results are not saved.
test_that("P-6: one press saves the results and writes the report; a failed save writes none", {
    testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
    project <- intRecProject()
    journey <- intRecJourney(project)
    bus <- journey$bus
    manager <- journey$manager
    words <- integrationRecordTexts()
    saved_results <- function() manager$.context$snapshot$exports[[INTEGRATION_MODEL_OPERATION]]$results
    # The model as after its training, before any save of its results.
    unsave <- function() {
        withWorkflowStateScope(manager, function() {
            snapshot <- manager$.context$snapshot
            snapshot$exports[[INTEGRATION_MODEL_OPERATION]]$results <- NULL
            publishWorkflowStateHead(manager$.context, snapshot)
        })
        bus$integration_results <- NULL
    }
    unsave()
    directory <- file.path(project$root, "one-press")
    record_args <- list(workflow_data = bus, paths = list(study_report_dir = directory), renderFn = intRecRender,
        withProgressFn = function(message, value, expr, ...) force(expr))
    # Both tabs in one session, as in the app.
    both <- function(input, output, session) {
        mod_integration_results_server("results", bus, project$paths)
        mod_integration_record_server("record", bus, record_args$paths, renderFn = intRecRender,
            withProgressFn = record_args$withProgressFn)
    }
    bus$integration_record <- NULL
    shiny::testServer(both, {
        session$flushReact()
        said <- function() gsub("&#39;", "'", output[["record-record_status"]]$html)
        expect_false(grepl("alert-warning", said(), fixed = TRUE))
        # The save of the results fails: no report, and the page names the part.
        real <- bus$integration_save_results
        bus$integration_save_results <- function() list(sentence = "The disk is full.", detail = NULL)
        session$setInputs(`record-save` = 1)
        expect_match(said(), sprintf(words[["record_results_failed"]], "The disk is full."), fixed = TRUE)
        expect_false(dir.exists(directory))
        expect_null(bus$integration_record)
        expect_match(output[["record-card_head"]]$html, "No new report", fixed = TRUE)
        # The results are then saved on their own tab: the failure is no longer said.
        session$setInputs(`results-save` = 1)
        session$flushReact()
        expect_false(grepl("could not be saved", said(), fixed = TRUE))
        # One press saves the results and writes the report.
        unsave()
        session$flushReact()
        bus$integration_save_results <- real
        session$setInputs(`record-save` = 2)
        session$flushReact()
        expect_match(said(), "alert-success", fixed = TRUE)
        expect_false(is.null(saved_results()))
        expect_false(is.null(bus$integration_results))
        expect_true(length(list.files(directory, "^integration_report")) == 1L)
        expect_identical(bus$tab_status$integration_record, "complete")
        # A second press whose save fails: the report written before is still the one in the folder.
        time <- bus$integration_record$saved_at
        bus$integration_save_results <- function() list(sentence = "The disk is full.", detail = NULL)
        session$setInputs(`record-save` = 3)
        expect_match(said(), sprintf(words[["record_kept"]], integrationTimeText(time)), fixed = TRUE)
        expect_false(grepl("Report made", output[["record-card_head"]]$html, fixed = TRUE))
        # A later save of the results, from the Results tab, puts the report out of date as before.
        results <- bus$integration_results
        results$saved_at <- results$saved_at + 60
        bus$integration_results <- results
        session$flushReact()
        expect_match(said(), "The analysis changed after the report was written.", fixed = TRUE)
        expect_null(bus$integration_record)
    })
})

test_that("P-6: a report that fails after a good save keeps the results and takes the earlier report off the page", {
    testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
    project <- intRecProject()
    journey <- intRecJourney(project)
    bus <- journey$bus
    words <- integrationRecordTexts()
    fails <- FALSE
    render <- function(record_path, output_dir, format) {
        if (fails) stop("no room left")
        intRecRender(record_path, output_dir, format)
    }
    saves <- 0
    bus$integration_save_results <- function() {
        saves <<- saves + 1
        results <- shiny::isolate(bus$integration_results)
        results$saved_at <- results$saved_at + saves
        bus$integration_results <- results
        NULL
    }
    real_bundle <- integrationWriteRecordBundle
    local_mocked_bindings(integrationWriteRecordBundle = function(...) {
        if (fails) stop("no room left")
        real_bundle(...)
    }, .package = "MultiScholaR")
    shiny::testServer(mod_integration_record_server, args = list(workflow_data = bus, paths = journey$paths,
        renderFn = render, withProgressFn = function(message, value, expr, ...) force(expr)), {
        session$flushReact()
        session$setInputs(save = 1)
        expect_match(output$record_status$html, "alert-success", fixed = TRUE)
        fails <<- TRUE
        session$setInputs(save = 2)
        session$flushReact()
        said <- output$record_status$html
        expect_match(said, "The results are saved. The report could not be written.", fixed = TRUE)
        expect_match(said, sprintf(integrationRecordTexts()[["record_old_file"]], "integration_report.docx"), fixed = TRUE)
        expect_match(output$card_head$html, "No new report", fixed = TRUE)
        expect_identical(saves, 2)
        expect_false(is.null(bus$integration_results))
        expect_null(bus$integration_record)
        expect_identical(bus$tab_status$integration_record, "pending")
        expect_null(output$methods)
    })
})

# UX review G3-34: no draft mark, no study's own word for the groups, and no empty table where pairing was not tested.
test_that("UX G3-34: the integration's words carry no DRAFT mark, and an untested pairing shows its reason alone", {
    words <- c(integrationGuiTexts(), integrationRecordTexts(), integrationCoregulationTexts())
    words <- words[!names(words) %in% "choice_convergence_mode_medium"]
    expect_identical(names(words)[grepl("DRAFT", words)], character())
    expect_identical(names(words)[grepl("\\bmedium\\b|\\bmedia\\b", words)], character())
    specs <- c(integrationMofaParameterSpec(), integrationResultsParameterSpec())
    expect_false(any(grepl("DRAFT", vapply(specs, function(entry) entry$settled_by %||% "", ""))))
    testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
    project <- intRecProject(pairs = TRUE)
    journey <- intRecJourney(project)
    shiny::testServer(mod_integration_results_server, args = list(workflow_data = journey$bus, paths = project$paths), {
        session$flushReact()
        table <- session$returned()$pairing_association
        expect_true(all(table$status == "cannot_test"))
        intro <- output$pairing_intro$html
        expect_match(intro, table$reason[[1L]], fixed = TRUE)
        expect_false(grepl("Arrangements compared", intro, fixed = TRUE))
        expect_error(output$pairing_table, class = "shiny.silent.error")
    })
})

# Audit M3 and N3: a model of an earlier sample table is named wherever it is reported or used.
test_that("UX audit M3: the record, report and study parameters of an out-of-date model say so", {
    testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
    project <- intRecProject()
    journey <- intRecJourney(project)
    bus <- journey$bus
    paths <- journey$paths
    changed <- shiny::isolate(bus$integration_alignment)
    changed$samples$group[[1L]] <- "other"
    bus$integration_alignment <- changed
    integrationMarkStaleModel(bus)
    shiny::testServer(mod_integration_record_server, args = list(workflow_data = bus, paths = paths, renderFn = intRecRender,
        withProgressFn = function(message, value, expr, ...) force(expr)), {
        session$setInputs(save = 1)
    })
    sentence <- "The sample table was changed after this model was trained"
    read <- function(name) paste(readLines(file.path(paths$study_report_dir, name), warn = FALSE), collapse = "\n")
    expect_match(read("analysis_record.json"), "model_table_changed", fixed = TRUE)
    expect_match(read("integration_report.docx"), sentence, fixed = TRUE)
    expect_match(read("study_parameters.txt"), sentence, fixed = TRUE)
    model <- openxlsx::read.xlsx(file.path(paths$study_report_dir, "analysis_record.xlsx"), sheet = "integration_model",
        check.names = FALSE)
    expect_identical(sum(grepl(sentence, model[[2L]], fixed = TRUE)), 1L)
})

test_that("UX audit M3: an enrichment of an out-of-date model ticks nothing and is named; co-regulation says so", {
    testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
    project <- intRecProject()
    journey <- intRecJourney(project)
    bus <- journey$bus
    paths <- journey$paths
    bus$integration_model_stale <- TRUE
    status <- shiny::isolate(bus$tab_status)
    status$integration_enrichment <- "disabled"
    bus$tab_status <- status
    testthat::local_mocked_bindings(runIntegrationEnrichment = function(...) list(entry = list(factor = "Factor1",
        view = "protein", database = "kegg", settings = list(test = "preranked", adjust_ruv_factors = FALSE)),
        run = list(value = list())), integrationEnrichmentSummary = function(...) "summary")
    stale <- "The sample table has changed since this model was trained."
    shiny::testServer(mod_integration_enrichment_server, args = list(workflow_data = bus, paths = paths,
        withProgressFn = function(message, value, expr, ...) force(expr)), {
        session$flushReact()
        session$setInputs(database = "kegg", run = 1)
        expect_identical(bus$tab_status$integration_enrichment, "disabled")
        expect_match(output$result$html, stale, fixed = TRUE)
    })
    shiny::testServer(mod_integration_coregulation_server, args = list(workflow_data = bus, paths = paths,
        probe = function(code) NULL, toggle = function(id, enabled) NULL), {
        session$flushReact()
        expect_match(output$filter_note$html, stale, fixed = TRUE)
    })
})

test_that("UX audit N3: a new model starts with all factors shown", {
    testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
    project <- intRecProject()
    journey <- intRecJourney(project)
    bus <- journey$bus
    seen <- new.env(parent = emptyenv())
    seen$selected <- character()
    testthat::local_mocked_bindings(updateSelectInput = function(session, inputId, ..., selected = NULL) {
        if (identical(inputId, "param_factors_shown")) seen$selected <- c(seen$selected, selected)
    }, .package = "shiny")
    shiny::testServer(mod_integration_results_server, args = list(workflow_data = bus, paths = journey$paths), {
        session$flushReact()
        session$setInputs(param_factors_shown = "Factor2")
        seen$selected <- character()
        model <- bus$integration_model
        model$trained_at <- model$trained_at + 60
        bus$integration_model <- model
        session$flushReact()
        expect_true(length(seen$selected) > 0L && all(seen$selected == "all"))
    })
})

test_that("model_names.tsv is written beside model.hdf5 only when the model file holds stand-ins", {
    standIns <- data.frame(kind = "sample", stand_in = "nonascii_sample_000001", name = "Jos\u00e9_1",
        stringsAsFactors = FALSE)
    for (with in c(FALSE, TRUE)) {
        project <- intRecProject()
        trainer <- function(views, options) c(intRecTrainer()(views, options), if (with) list(stand_in_names = standIns))
        journey <- intRecJourney(project, trainer = trainer)
        # An earlier model's table, left in the folder the record is saved to.
        dir.create(file.path(project$root, "bundle"))
        writeLines("old", file.path(project$root, "bundle", "model_names.tsv"))
        bundle <- integrationWriteRecordBundle(journey$manager, file.path(project$root, "bundle"), renderFn = intRecRender)
        expect_identical("model_names.tsv" %in% basename(bundle$files), with)
        expect_identical(file.exists(file.path(project$root, "bundle", "model_names.tsv")), with)
        if (with) {
            written <- utils::read.delim(file.path(project$root, "bundle", "model_names.tsv"), encoding = "UTF-8")
            expect_identical(written$name_in_model_file, "nonascii_sample_000001")
            expect_identical(written$name, "Jos\u00e9_1")
        }
    }
})

test_that("after a new training the card says when the earlier record was saved and what to do", {
    testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
    project <- intRecProject()
    journey <- intRecJourney(project)
    bus <- journey$bus
    words <- integrationRecordTexts()
    shiny::testServer(mod_integration_record_server, args = list(workflow_data = bus, paths = journey$paths,
        renderFn = intRecRender, withProgressFn = function(message, value, expr, ...) force(expr)), {
        said <- function() gsub("&#39;", "'", output$record_status$html)
        session$flushReact()
        session$setInputs(save = 1)
        expect_match(said(), "alert-success", fixed = TRUE)
        when <- integrationTimeText(saved$saved_at)
        # An enrichment takes the report off the page first: the time is still known after the next training.
        bus$integration_enrichment <- list(entry = "Factor1", run_at = 1)
        session$flushReact()
        model <- bus$integration_model
        model$trained_at <- Sys.time() + 1
        bus$integration_model <- model
        bus$integration_results <- NULL
        session$flushReact()
        expect_match(output$card_head$html, "Out of date", fixed = TRUE)
        expect_match(said(), sprintf(words[["record_earlier"]], when), fixed = TRUE)
        expect_match(said(), sprintf(words[["record_earlier_save"]], words[["record_button"]]), fixed = TRUE)
        # After a new import, before a training, the page only asks for the training.
        bus$integration_model <- NULL
        session$flushReact()
        expect_false(grepl("Out of date", output$card_head$html, fixed = TRUE))
        expect_match(said(), words[["record_not_ready"]], fixed = TRUE)
        expect_false(grepl("were made before", said(), fixed = TRUE))
        bus$integration_model <- model
        session$flushReact()
        expect_match(said(), sprintf(words[["record_earlier"]], when), fixed = TRUE)
    })
})

test_that("the factor summary table scrolls in a named region", {
    html <- as.character(htmltools::renderTags(mod_integration_results_ui("integration_results"))$html)
    name <- integrationLayoutTexts()[["results_summary_scroll"]]
    expect_match(html, sprintf('tabindex="0" role="region" aria-label="%s"', name), fixed = TRUE)
})
