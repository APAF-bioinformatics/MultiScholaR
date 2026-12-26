# UX review 2026-12-22, A2 runtime check: Shiny draws no output of a hidden tab, so the browser acknowledgement of a step that
# finished on another tab never arrives within the 30 s the server waits. This is the precondition of the false "error"
# (the server-side release is covered by test-ux-qc-revert-1222.R). The page is the acknowledgement script of the
# Quality Control tabs with the result outputs on a second tab.

test_that("A2: a hidden tab is not acknowledged within 30 s and draws when it is opened", {
    skip_if_no_e2e_browser()
    skip_on_cran()
    script <- workflowPeptideSampleAckScript()
    ui <- shiny::fluidPage(
        shiny::tags$head(shiny::tags$script(shiny::HTML(script))),
        shiny::tabsetPanel(id = "tabs",
            shiny::tabPanel("first", shiny::actionButton("apply", "Apply")),
            shiny::tabPanel("second", shiny::verbatimTextOutput("result"), shiny::plotOutput("plot", height = "100px"))),
        shiny::textOutput("acknowledged"))
    server <- function(input, output, session) {
        value <- shiny::reactiveVal(NULL)
        output$result <- shiny::renderText({ shiny::req(value()); "accepted result" })
        output$plot <- shiny::renderPlot({
            shiny::req(value())
            grid::grid.draw(grid::textGrob("accepted plot"))
        }, alt = function() { shiny::req(value()); "Figure: accepted plot" })
        output$acknowledged <- shiny::renderText(input$ack$request_id)
        shiny::observeEvent(input$apply, {
            value(1L)
            session$onFlushed(function() session$sendCustomMessage("multischolar-perf107-ready",
                list(request_id = "one", content_id = "c", expected_text = "accepted result",
                    plot_identity = "Figure: accepted plot", text_id = "result", plot_id = "plot",
                    input_id = "ack")), once = TRUE)
        })
    }
    environment(server) <- globalenv()
    app <- shinytest2::AppDriver$new(shiny::shinyApp(ui, server), name = "a2-hidden-tab", load_timeout = 60000)
    withr::defer(app$stop())
    app$wait_for_js("!!window.MultiScholaRPerf107Ack", timeout = 20000)
    app$run_js("document.getElementById('apply').click(); true")
    Sys.sleep(33)
    state <- app$get_js("JSON.stringify(window.MultiScholaRPerf107AckState)")
    cat("hidden-tab ack state:", state, "\n")
    expect_true(isTRUE(app$get_js("window.MultiScholaRPerf107AckState.timed_out === true")))
    expect_false(isTRUE(app$get_js("window.MultiScholaRPerf107AckState.sent === true")))
    app$run_js("document.querySelector('a[data-value=\"second\"]').click(); true")
    app$wait_for_js("(function(){var i=document.querySelector('#plot img'); return !!i && i.complete && i.naturalWidth>0 && i.alt==='Figure: accepted plot'})()",
        timeout = 20000)
    expect_identical(app$get_js("document.getElementById('result').textContent"), "accepted result")
})

# A1 in a real browser: the button's label follows the history, a press opens the question, and the question's
# "Undo" runs the undo. The page carries the package's own helper functions (read from the source) over a fake history.
test_that("A1: the Undo button names its step, asks first and undoes on confirmation", {
    skip_if_no_e2e_browser()
    skip_on_cran()
    source_file <- normalizePath(testthat::test_path("..", "..", "R", "utils_workflow_dia_products.R"), mustWork = TRUE)
    app_dir <- withr::local_tempdir()
    writeLines(c(
        sprintf("source_file <- %s", deparse(source_file)),
        "keep <- c('DIA_QC_STEP_TITLES', 'DIA_QC_PEPTIDE_STEP_TITLES', 'qcUndoStepTitle', 'qcUndoBelowFloor', 'qcUndoPlan', 'qcUndoWhere', 'qcUndoLabel', 'qcUndoConfirmText', 'markStepsUndone', 'installQcUndoGuard')",
        "for (e in parse(source_file)) if (is.call(e) && is.name(e[[2]]) && as.character(e[[2]]) %in% keep) eval(e, globalenv())",
        "assign('diaStateHistory', function(manager) manager$history, envir = globalenv())",
        # No step runs here, and what an undo marks on the other tabs is tested with the real owner.
        "assign('workflowPressRefused', function(...) FALSE, envir = globalenv())",
        "assign('markStepsUndone', function(...) invisible(NULL), envir = globalenv())",
        "ui <- shiny::fluidPage(shiny::actionButton('undo_btn', 'Undo last step'), shiny::textOutput('undone'))",
        "server <- function(input, output, session) {",
        "  workflow <- shiny::reactiveValues(state_manager = list(history = c('raw_data_s4', 'qvalue_filtered', 'intensity_filtered', 'sample_filtered')))",
        "  count <- shiny::reactiveVal(0L)",
        "  installQcUndoGuard(input, 'undo_btn', workflow, undo = function() {",
        "    count(count() + 1L)",
        "    h <- workflow$state_manager$history",
        "    workflow$state_manager <- list(history = h[-length(h)])",
        "  })",
        "  output$undone <- shiny::renderText(paste('undone', count()))",
        "}",
        "shiny::shinyApp(ui, server)"), file.path(app_dir, "app.R"))
    app <- shinytest2::AppDriver$new(app_dir, name = "undo-guard", load_timeout = 60000)
    withr::defer(app$stop())
    label <- function() app$get_js("document.getElementById('undo_btn').textContent.trim()")
    app$wait_for_js("document.getElementById('undo_btn').textContent.trim() === 'Undo last step (Sample Quality)'", timeout = 20000)
    app$run_js("document.getElementById('undo_btn').click(); true")
    app$wait_for_js("!!document.getElementById('undo_btn_confirm')", timeout = 20000)
    expect_match(app$get_js("document.querySelector('.modal-body').textContent"),
        "Undo Sample Quality? The table goes back to how it was after Intensity Filter.", fixed = TRUE)
    expect_identical(app$get_js("document.getElementById('undone').textContent"), "undone 0")
    app$run_js("document.getElementById('undo_btn_confirm').click(); true")
    app$wait_for_js("document.getElementById('undone').textContent === 'undone 1'", timeout = 20000)
    app$wait_for_js("document.getElementById('undo_btn').textContent.trim() === 'Undo last step (Intensity Filter)'", timeout = 20000)
    expect_identical(label(), "Undo last step (Intensity Filter)")
})
