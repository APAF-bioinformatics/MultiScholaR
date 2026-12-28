# P-6, in a real browser: a double press of "Save the results and write the report" acts once. The save is a stand-in
# that holds R and then fails, so the page counts how often it ran.
library(testthat)

intOnePressApp <- function(env = parent.frame()) {
    root <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
    dir <- withr::local_tempdir(.local_envir = env)
    writeLines(c(
        sprintf("suppressMessages(pkgload::load_all(%s, export_all = TRUE, helpers = FALSE, quiet = TRUE))", deparse(root)),
        "ui <- shiny::fluidPage(shinyjs::useShinyjs(), mod_integration_record_ui('r'), shiny::textOutput('count'))",
        "server <- function(input, output, session) {",
        "    count <- shiny::reactiveVal(0)",
        "    bus <- shiny::reactiveValues(state_manager = list(), integration_model = list(reference = 1),",
        "        tab_status = list())",
        "    bus$integration_save_results <- function() {",
        "        Sys.sleep(2)",
        "        count(shiny::isolate(count()) + 1)",
        "        list(sentence = 'Stand-in.', detail = NULL)",
        "    }",
        "    mod_integration_record_server('r', bus, list())",
        "    output$count <- shiny::renderText(sprintf('saves: %d', count()))",
        "}",
        "shiny::shinyApp(ui, server)"), file.path(dir, "app.R"))
    dir
}

test_that("a double press of the Record button saves once", {
    skip_if_no_e2e_browser()
    skip_on_cran()
    app <- shinytest2::AppDriver$new(app_dir = intOnePressApp(), name = "integration-one-press", load_timeout = 300000L,
        timeout = 60000L, width = 1366L, height = 768L)
    withr::defer(app$stop())
    count <- function() app$get_js("document.getElementById('count').innerText")
    app$wait_for_js("document.getElementById('count').innerText === 'saves: 0'", timeout = 60000L)
    app$wait_for_js("!document.getElementById('r-save').disabled", timeout = 30000L)
    press <- "document.getElementById('r-save').click()"
    app$run_js(press)
    Sys.sleep(0.3)
    app$run_js(press)
    app$wait_for_js("document.getElementById('count').innerText !== 'saves: 0'", timeout = 30000L)
    Sys.sleep(5)
    expect_identical(count(), "saves: 1")
    # Once the first press has been answered the button works again.
    app$run_js(press)
    app$wait_for_js("document.getElementById('count').innerText === 'saves: 2'", timeout = 30000L)
    expect_identical(count(), "saves: 2")
})
