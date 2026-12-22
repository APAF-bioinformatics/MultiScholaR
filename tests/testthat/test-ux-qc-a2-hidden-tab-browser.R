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
