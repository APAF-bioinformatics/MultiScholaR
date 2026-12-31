# The DIA / DIA with limpa differential-analysis, enrichment and summary fixes of the UX review (A9, A10, A26-A33, A41,
# A42, A45). Each test fails on the code before the fix.

uxHtml <- function(ui) paste(as.character(htmltools::renderTags(ui)$html), collapse = "")

test_that("A9 the proteomics DA server renders the residual-df and RUV-association warnings the layout reserves", {
    da <- omicGuiConfig("proteomics")$da
    testthat::local_mocked_bindings(omicGuiFunction = function(name) function(...) invisible(NULL))
    workflow <- shiny::reactiveValues(state_manager = NULL, state_update_trigger = 0L, tab_status = NULL)
    module <- function(id) shiny::moduleServer(id, function(input, output, session) {
        runOmicDaPluginServer(input, output, session, workflow, list(), "proteomics", "label", da, NULL)
    })
    shiny::testServer(module, {
        registered <- names(session$.__enclos_env__$private$outs)
        expect_true(any(grepl("da_residual_df_lines$", registered)))
        expect_true(any(grepl("ruv_association_warning$", registered)))
    })
})

test_that("A10 on the DIA with limpa route the fold-change cutoff says it is not part of the test", {
    da <- omicGuiConfig("proteomics")$da
    expect_match(omicDaLimpaLfcLabel(), "not part of limpa's test", fixed = TRUE)
    labels <- list()
    testthat::local_mocked_bindings(updateNumericInput = function(session, inputId, label = NULL, ...) {
        labels[[inputId]] <<- label
        invisible(NULL)
    }, .package = "shiny")
    testthat::local_mocked_bindings(omicGuiFunction = function(name) function(...) invisible(NULL))
    manager <- new.env()
    manager$workflow_type <- "DIA_LIMPA"
    workflow <- shiny::reactiveValues(state_manager = manager, state_update_trigger = 0L, tab_status = NULL)
    module <- function(id) shiny::moduleServer(id, function(input, output, session) {
        runOmicDaPluginServer(input, output, session, workflow, list(), "proteomics", "label", da, NULL)
    })
    shiny::testServer(module, {
        session$flushReact()
        expect_identical(labels[["treat_lfc_cutoff"]], omicDaLimpaLfcLabel())
    })
})

test_that("A26 the status says what is missing before it says to press Run", {
    texts <- omicGuiConfig("proteomics")$da$texts
    expect_match(diaDaStatusView(FALSE, NULL, texts, ready = FALSE), "No data is loaded yet", fixed = TRUE)
    expect_match(diaDaStatusView(FALSE, c("B_vs_A", "C_vs_A"), texts, ready = TRUE), "2 comparisons will be tested", fixed = TRUE)
    expect_match(diaDaStatusView(FALSE, "B_vs_A", texts, ready = TRUE), "1 comparison will be tested", fixed = TRUE)
    expect_match(diaDaStatusView(TRUE, "B_vs_A", texts, ready = FALSE), "Analysis Complete", fixed = TRUE)
})

test_that("A27 the buttons of a table paged from the store say they save the page shown", {
    texts <- vapply(diaDisplayTablePageButtons(), `[[`, "", "text")
    expect_identical(texts, c("Copy this page", "CSV (this page)", "Excel (this page)"))
    html <- uxHtml(mod_prot_da_ui("da"))
    expect_match(html, "Rows per page:", fixed = TRUE)
    expect_false(grepl("Max Rows:", html, fixed = TRUE))
})

test_that("A28 A30 the enrichment tab says every comparison is analysed and what its download holds", {
    html <- uxHtml(mod_prot_enrich_ui("enrich"))
    expect_match(html, "Comparison to display:", fixed = TRUE)
    expect_match(html, "Every comparison is analysed when you press Run", fixed = TRUE)
    expect_match(html, "Download results for this comparison (.zip)", fixed = TRUE)
    expect_false(grepl("Download All Results", html, fixed = TRUE))
    expect_identical(omicEnrichCompletedText("B_vs_A", list(a = 1, b = 2)),
        "Enrichment finished for all 2 comparisons. Showing: B_vs_A.")
    expect_identical(omicEnrichCompletedText("B_vs_A", list(a = 1)), "Enrichment finished for all 1 comparison. Showing: B_vs_A.")
})

test_that("A29 with Direction All the enrichment plot holds the up and the down list", {
    bar <- function(label) plotly::plot_ly(x = 1:2, y = c(1, 2), type = "bar", name = label)
    testthat::local_mocked_bindings(resolveEnrichmentPlotly = function(results, contrast, direction) bar(direction))
    both <- resolveEnrichmentDirectionPlot(NULL, "c", c("up", "down"))
    expect_gte(length(plotly::plotly_build(both)$x$data), 2L)
    one <- resolveEnrichmentDirectionPlot(NULL, "c", "down")
    expect_identical(plotly::plotly_build(one)$x$data[[1L]]$name, "down")
    testthat::local_mocked_bindings(resolveEnrichmentPlotly = function(results, contrast, direction) if (direction == "down") bar("down"))
    expect_identical(plotly::plotly_build(resolveEnrichmentDirectionPlot(NULL, "c", c("up", "down")))$x$data[[1L]]$name, "down")
})

test_that("A31 the STRING tab runs nothing and says where STRING enrichment is", {
    html <- uxHtml(mod_prot_enrich_ui("enrich"))
    expect_match(html, "STRING enrichment is not run on this tab", fixed = TRUE)
    expect_match(html, "Integration module", fixed = TRUE)
    expect_false(grepl("stringdb_ranking_method", html, fixed = TRUE))
    status <- formatProtEnrichStatusText(TRUE, list(method = "gprofiler2", species_name = "Homo sapiens"), "A", 0, 0, 0.05,
        data.frame(term = "x"), NULL, data.frame(network = "n"))
    expect_false(grepl("STRING-DB", status, fixed = TRUE))
    method <- formatProtEnrichAnalysisMethodText(list(method = "gprofiler2", supported = TRUE, species_name = "Homo sapiens"))
    expect_match(method, "This run will use: g:Profiler, for Homo sapiens. It tests GO, KEGG and Reactome terms.", fixed = TRUE)
    expect_false(grepl("All enrichment methods available", method, fixed = TRUE))
})

test_that("A32 the heatmap legend names the scaling chosen", {
    expect_identical(protDaHeatmapLegendName("row"), "Z-score (per protein)")
    expect_identical(protDaHeatmapLegendName("column"), "Z-score (per sample)")
    expect_identical(protDaHeatmapLegendName("both"), "Z-score (per protein, then per sample)")
    expect_identical(protDaHeatmapLegendName("none"), "log2 intensity")
})

test_that("A33 a finished DA opens the Summary, a skipped Enrichment does not hold the step bar, a report completes the Summary", {
    status <- list(differential_expression = "complete", enrichment_analysis = "disabled", session_summary = "disabled")
    opened <- advanceOmicWorkflowStatus(status, "differential_expression", "enrichment_analysis", "session_summary", skippable = TRUE)
    expect_identical(opened$enrichment_analysis, "pending")
    expect_identical(opened$session_summary, "pending")
    expect_identical(advanceOmicWorkflowStatus(status, "differential_expression", "enrichment_analysis", "session_summary")$session_summary,
        "disabled")
    expect_identical(omicGuiConfig("proteomics")$shell$chain_rules$optional, "enrichment_analysis")
    steps <- omicWorkflowSteps(omicGuiConfig("proteomics")$shell$tabs, "enrichment_analysis")
    bar <- uxHtml(render_workflow_stepper(steps, c(opened, list(setup_import = "complete", design_matrix = "complete",
        quality_control = "complete", normalization = "complete"))))
    expect_match(bar, "Enrich (optional)", fixed = TRUE)
    current <- regmatches(bar, gregexpr('(?s)stepper-step step-current.{0,400}', bar, perl = TRUE))[[1L]]
    expect_length(current, 1L)
    expect_match(current, "Summary", fixed = TRUE)
    # the report marks the Summary done
    testthat::local_mocked_bindings(renderWorkflowSummaryReport = function(...) list(path = tempfile(fileext = ".html")))
    workflow <- shiny::reactiveValues(tab_status = opened)
    module <- function(id) shiny::moduleServer(id, function(input, output, session) {
        values <- shiny::reactiveValues(files_copied = TRUE, report_generated = FALSE)
        omicSummaryReport(output, values, "label", "description", list(), "proteomics", workflow, list())
    })
    shiny::testServer(module, expect_identical(shiny::isolate(workflow$tab_status$session_summary), "complete"))
})

test_that("A41 a failed report tells installed-app users where the log is", {
    withr::with_envvar(c(MSR_BUNDLE = "/opt/multischolar"), {
        hint <- workflowSummaryFailureHint()
        expect_match(hint, "Open the logs folder", fixed = TRUE)
        expect_false(grepl("R console", hint, fixed = TRUE))
    })
    withr::with_envvar(c(MSR_BUNDLE = ""), expect_match(workflowSummaryFailureHint(), "Check R console", fixed = TRUE))
})

test_that("A42 runtime check: the exported session state cannot be reopened, and the status says so", {
    dir <- withr::local_tempdir()
    payload <- prepareProtSummarySessionStateExport(list(proteomics = list(source_dir = dir)), "proteomics", "label", "d",
        TRUE, TRUE, TRUE, "report.html", workflowData = NULL,
        summariseWorkflowMetadataFn = function(workflowData) list(workflow_type = "DIA", report_template = "t", parameters = list()))
    expect_error(validateProtDaFilteredSession(payload$sessionState, source_dir = dir), "ProteinQuantitativeData")
    expect_match(omicSummarySessionStateNote(), "cannot reopen it", fixed = TRUE)
    expect_match(omicSummarySessionStateNote("proteomics"), "'Export Filtered Data Session'", fixed = TRUE)
    expect_match(omicSummarySessionStateNote("lipidomics"), "'Export Normalised Data'", fixed = TRUE)
    expect_match(omicSummarySessionStateNote("metabolomics"), "'Export Normalised Data'", fixed = TRUE)
    # VAL-1254: transcriptomics has a session export too.
    expect_match(omicSummarySessionStateNote("transcriptomics"), "'Export Normalised Data'", fixed = TRUE)
})

test_that("A45 the out-of-date enrichment notice has no DRAFT prefix", {
    notice <- omicEnrichResultsNotCurrentNotice()
    expect_false(grepl("DRAFT", notice, fixed = TRUE))
    expect_match(notice, "These enrichment results are out of date", fixed = TRUE)
    expect_match(notice, "Press Run Enrichment Analysis again", fixed = TRUE)
})

test_that("F2 the DA status and Run button hold back on limpa while the RUV-III covariates are pending or failed", {
    manager <- new.env()
    manager$workflow_type <- "DIA_LIMPA"
    manager$current_state <- "correlation_filtered"
    workflow <- list(state_manager = manager, ruv_correction_selected = TRUE, ruv_run_failed = FALSE)
    pending <- omicDaPluginRunBlocker(workflow)
    expect_match(pending, "RUV-III", fixed = TRUE)
    texts <- omicGuiConfig("proteomics")$da$texts
    status <- diaDaStatusView(FALSE, "B_vs_A", texts, ready = TRUE, blocker = pending)
    expect_match(status, "^\\[NOT READY\\].*RUV-III")
    expect_false(grepl("[READY]", status, fixed = TRUE))
    manager$current_state <- "ruv_covariates"
    expect_null(omicDaPluginRunBlocker(workflow))
    workflow$ruv_run_failed <- TRUE
    expect_identical(omicDaPluginRunBlocker(workflow), protNormRuvFailedTexts()$da)
    expect_null(omicDaPluginRunBlocker(list(state_manager = manager, ruv_correction_selected = FALSE)))
    states <- list()
    testthat::local_mocked_bindings(toggleState = function(id, condition = TRUE, ...) states[[id]] <<- condition, .package = "shinyjs")
    tab <- omicDaTabState()
    tab$current_s4_object <- structure(list(), class = "fake")
    wf <- shiny::reactiveValues(state_manager = manager, ruv_correction_selected = TRUE, ruv_run_failed = FALSE,
        contrasts_tbl = data.frame(contrasts = "groupA-groupB"))
    manager$current_state <- "correlation_filtered"
    shiny::testServer(function(id) shiny::moduleServer(id, function(input, output, session) registerOmicDaPage(session, output, input, tab, wf,
        omicGuiConfig("proteomics")$da, NULL)), {
        session$flushReact()
        expect_false(states[["run_da_analysis"]])
        manager$current_state <- "ruv_covariates"
        wf$ruv_correction_selected <- FALSE
        session$flushReact()
        expect_true(states[["run_da_analysis"]])
    })
})

test_that("F3 the RUV association warning reads the limpa record's protein_ruv_covariates step", {
    manager <- structure(list(), class = "DIAStateAdapter")
    outcomes <- list(ruv_group_association = 0.9, ruv_group_association_threshold = 0.3, ruv_group_association_outcome = "detectable",
        ruv_group_association_reference = 0.5)
    testthat::local_mocked_bindings(buildWorkflowAnalysisRecord = function(manager) list(steps = list(
        list(operation = "protein_ruv_covariates", outcomes = outcomes))))
    testthat::local_mocked_bindings(omicGuiRuvDesignEnabled = function(omic) TRUE)
    lines <- omicDaRuvAssociationLines(manager, "proteomics")
    expect_length(lines, 1L)
    expect_match(lines, "0.900", fixed = TRUE)
})

test_that("F4 the side-by-side enrichment plot has one overall title above the list labels", {
    bar <- function(label) plotly::plot_ly(x = 1:2, y = c(1, 2), type = "bar", name = label)
    testthat::local_mocked_bindings(resolveEnrichmentPlotly = function(results, contrast, direction) bar(direction))
    results <- createEnrichmentResults(tibble::tibble(contrasts = "groupB-groupA", friendly_names = "B_vs_A"))
    built <- plotly::plotly_build(resolveEnrichmentDirectionPlot(results, "B_vs_A", c("up", "down")))
    expect_identical(built$x$layout$title$text, "Enrichment for B compared with A (up and down lists)")
    expect_gte(built$x$layout$margin$t, 80)
    expect_true(all(vapply(built$x$layout$annotations, function(a) a$y <= 1.05, logical(1))))
})

test_that("nits: DIA, TMT and LFQ keep the fold-change label, the download summary has no STRING count", {
    expect_identical(omicGuiConfig("proteomics")$da$lfc$label, "Log Fold-Change Cutoff:")
    labels <- list()
    testthat::local_mocked_bindings(updateNumericInput = function(session, inputId, label = NULL, ...) {
        labels[[inputId]] <<- label
        invisible(NULL)
    }, .package = "shiny")
    testthat::local_mocked_bindings(omicGuiFunction = function(name) function(...) invisible(NULL))
    for (type in c("DIA", "TMT", "LFQ")) {
        manager <- new.env()
        manager$workflow_type <- type
        workflow <- shiny::reactiveValues(state_manager = manager, state_update_trigger = 0L, tab_status = NULL)
        module <- function(id) shiny::moduleServer(id, function(input, output, session) {
            runOmicDaPluginServer(input, output, session, workflow, list(), "proteomics", "label", omicGuiConfig("proteomics")$da, NULL)
        })
        shiny::testServer(module, session$flushReact())
        expect_null(labels[["treat_lfc_cutoff"]], info = type)
    }
    src <- paste(deparse(body(writeProtEnrichResultsDownloadArchive)), collapse = "")
    expect_false(grepl("STRING-DB networks", src, fixed = TRUE))
    expect_identical(omicEnrichCompletedText("A", list(1)), "Enrichment finished for all 1 comparison. Showing: A.")
})
