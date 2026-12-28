library(testthat)

# Browser: a dropdown choice made while the server is sending that dropdown again. The integration Results and
# co-regulation tabs send back the value the server had before the pick; this drives the pick into that window.

uipApp <- function(body) {
    root <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
    dir <- tempfile("uip-app-")
    dir.create(dir)
    writeLines(c(
        "options(MultiScholaR.integration_gui = TRUE, MultiScholaR.coregulation_view = TRUE)",
        sprintf("suppressMessages(pkgload::load_all(%s, export_all = TRUE, helpers = FALSE, quiet = TRUE))", deparse(root)),
        body), file.path(dir, "app.R"))
    dir
}

uipStart <- function(dir, name) shinytest2::AppDriver$new(app_dir = dir, name = name, load_timeout = 240000L,
    timeout = 60000L, width = 1440L, height = 1100L)

uipValue <- function(app, id) app$get_js(sprintf("String(Shiny.shinyapp.$inputValues['%s'])", id))

uipChoices <- function(app, id) unlist(app$get_js(sprintf(
    "Object.keys(document.getElementById('%s').selectize.options)", id)))

# `trigger` (JS) starts the server work that sends the dropdown `id` again; `value` is picked `delay` ms later.
uipPick <- function(app, trigger, id, value, delay) {
    app$run_js(sprintf("%s; setTimeout(function(){document.getElementById('%s').selectize.setValue('%s');}, %d);",
        trigger, id, value, delay))
    Sys.sleep(delay / 1000 + 1)
    app$wait_for_idle(2000, timeout = 120000L)
    uipValue(app, id)
}

test_that("integration Results: a factor picked while the settings are recomputed stays picked", {
    skip_if_no_e2e_browser()
    testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
    tests <- normalizePath(testthat::test_path(), mustWork = TRUE)
    app <- uipStart(uipApp(c(
        sprintf("src <- readLines(%s)", deparse(file.path(tests, "test-integration-results.R"))),
        "eval(parse(text = src[seq_len(grep('^test_that', src)[1L] - 1L)]))",
        sprintf("testthat::local_edition(3); setwd(%s)", deparse(tests)),
        "keep <- new.env()",
        "paths <- intResProject(.local_envir = keep)",
        "fixture <- intResModel(paths, .local_envir = keep)",
        "ui <- shiny::fluidPage(shinyjs::useShinyjs(), mod_integration_results_ui('r'))",
        "server <- function(input, output, session) {",
        "    bus <- do.call(shiny::reactiveValues, omicWorkflowInitialBus(integrationGuiConfig()$shell))",
        "    bus$state_manager <- fixture$manager",
        "    bus$integration_model <- fixture$model",
        "    mod_integration_results_server('r', bus, paths)",
        "}",
        "shiny::shinyApp(ui, server)")), "uip-results")
    withr::defer(app$stop())
    app$wait_for_js("Object.keys((document.getElementById('r-weights_factor')||{selectize:{options:{}}}).selectize.options).length>1",
        timeout = 180000L)
    app$wait_for_idle(3000)
    factors <- uipChoices(app, "r-weights_factor")
    expect_gt(length(factors), 1L)
    top <- 10L
    lost <- character()
    # Control: the same pick with nothing sent stays.
    value <- setdiff(factors, uipValue(app, "r-weights_factor"))[[1L]]
    expect_identical(uipPick(app, "0", "r-weights_factor", value, 0L), value)
    for (delay in c(0L, 20L, 60L, 150L, 300L, 600L, 1000L, 8000L)) {
        top <- top + 1L
        value <- setdiff(factors, uipValue(app, "r-weights_factor"))[[1L]]
        got <- uipPick(app, sprintf("Shiny.setInputValue('r-param_top_features', %d, {priority:'event'})", top),
            "r-weights_factor", value, delay)
        message(sprintf("UIP results delay %d ms: picked %s, shown %s", delay, value, got))
        if (!identical(got, value)) lost <- c(lost, paste(delay, "ms"))
    }
    expect_identical(lost, character())
})

test_that("co-regulation: a factor picked while a model is taken in stays picked", {
    skip_if_no_e2e_browser()
    testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
    helper <- normalizePath(testthat::test_path("helper-kit436-coregulation.R"), mustWork = TRUE)
    store <- withr::local_tempdir()
    app <- uipStart(uipApp(c(
        sprintf("source(%s)", deparse(helper)),
        sprintf("imported <- k436CoregulationImport(%s, env = new.env())", deparse(store)),
        "ui <- shiny::fluidPage(shinyjs::useShinyjs(), shiny::actionButton('again', 'again'),",
        "    mod_integration_coregulation_ui('co'))",
        "server <- function(input, output, session) {",
        "    bus <- do.call(shiny::reactiveValues, omicWorkflowInitialBus(integrationGuiConfig()$shell))",
        "    bus$state_manager <- imported$manager",
        "    bus$integration_import <- list(imported = TRUE)",
        "    bus$integration_model <- list(n = 0)",
        "    shiny::observeEvent(input$again, bus$integration_model <- list(n = input$again))",
        "    mod_integration_coregulation_server('co', bus, list(), read_model = function(manager, trained) {",
        "        Sys.sleep(0.5)",
        "        k436CoregulationModel()",
        "    })",
        "}",
        "shiny::shinyApp(ui, server)")), "uip-coregulation")
    withr::defer(app$stop())
    app$wait_for_js("Object.keys((document.getElementById('co-factor')||{selectize:{options:{}}}).selectize.options).length>=2",
        timeout = 180000L)
    app$wait_for_idle(3000)
    factors <- setdiff(uipChoices(app, "co-factor"), "")
    expect_gt(length(factors), 1L)
    again <- 0L
    lost <- character()
    # Control: the same pick with nothing sent stays.
    value <- setdiff(factors, uipValue(app, "co-factor"))[[1L]]
    expect_identical(uipPick(app, "0", "co-factor", value, 0L), value)
    for (delay in c(0L, 20L, 60L, 150L, 300L, 450L, 8000L)) {
        again <- again + 1L
        value <- setdiff(factors, uipValue(app, "co-factor"))[[1L]]
        got <- uipPick(app, sprintf("Shiny.setInputValue('again', %d, {priority:'event'})", again), "co-factor", value, delay)
        message(sprintf("UIP coregulation delay %d ms: picked %s, shown %s", delay, value, got))
        if (!identical(got, value)) lost <- c(lost, paste(delay, "ms"))
    }
    expect_identical(lost, character())
})
