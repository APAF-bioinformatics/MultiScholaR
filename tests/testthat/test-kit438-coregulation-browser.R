# KIT-438 C6: the co- and anti-regulation tab in a real headless browser, by KIT-438 section 6's route: a temporary app
# directory driven by `shinytest2::AppDriver$new(app_dir = <directory>)` (the shared harness's `app_dir` surface is fixed to
# inst/app, so the helper is not used for the launch and is not edited), the module mounted on a bus that holds the
# fixture's import, and a real mouse press and release at the marker's pixel position (plotly's own hit-testing runs; a
# synthetic plotly event is not accepted as the click). A skipped case has no result: the run's tests.tsv shows it.

k438AppDir <- function(store_root) {
    root <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
    helper <- normalizePath(testthat::test_path("helper-kit436-coregulation.R"), mustWork = TRUE)
    dir <- tempfile("kit438-app-")
    dir.create(dir)
    writeLines(c(
        "options(MultiScholaR.integration_gui = TRUE, MultiScholaR.coregulation_view = TRUE)",
        sprintf("suppressMessages(pkgload::load_all(%s, export_all = TRUE, helpers = FALSE, quiet = TRUE))", deparse(root)),
        sprintf("source(%s)", deparse(helper)),
        sprintf("imported <- k436CoregulationImport(%s, env = new.env())", deparse(store_root)),
        "ui <- shiny::fluidPage(shinyjs::useShinyjs(), mod_integration_coregulation_ui('co'))",
        "server <- function(input, output, session) {",
        "    bus <- do.call(shiny::reactiveValues, omicWorkflowInitialBus(integrationGuiConfig()$shell))",
        "    bus$state_manager <- imported$manager",
        "    bus$integration_import <- list(imported = TRUE)",
        "    mod_integration_coregulation_server('co', bus, list())",
        "}",
        "shiny::shinyApp(ui, server)"), file.path(dir, "app.R"))
    dir
}

# The pixel position, in the viewport, of the data point (x, y) of the sub-plot with axes number `axis`.
k438Pixel <- function(app, axis, x, y) {
    code <- sprintf(paste0("(function(){var el=document.getElementById('co-grid');",
        "var gd=el._fullLayout?el:el.querySelector('.js-plotly-plot');gd.scrollIntoView({block:'center'});",
        "var b=gd.getBoundingClientRect();var xa=gd._fullLayout.xaxis%s,ya=gd._fullLayout.yaxis%s;",
        "return [b.left+xa._offset+xa.d2p(%s), b.top+ya._offset+ya.d2p(%s)];})()"), axis, axis, x, y)
    as.numeric(unlist(app$get_js(code)))
}

k438Click <- function(app, position) {
    chrome <- app$get_chromote_session()
    chrome$Input$dispatchMouseEvent(type = "mouseMoved", x = position[[1L]], y = position[[2L]])
    Sys.sleep(0.5)
    chrome$Input$dispatchMouseEvent(type = "mousePressed", x = position[[1L]], y = position[[2L]], button = "left", clickCount = 1L)
    chrome$Input$dispatchMouseEvent(type = "mouseReleased", x = position[[1L]], y = position[[2L]], button = "left", clickCount = 1L)
}

test_that("KIT-438 C6: one real click on a glyph fills the details panel and selects the table row", {
    if (!exists("integrationCoregulationViewEnabled", mode = "function")) {
        expect_true(FALSE, label = "integrationCoregulationViewEnabled exists")
        return(invisible())
    }
    skip_if_no_e2e_browser()
    testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
    store_root <- withr::local_tempdir()
    app_dir <- k438AppDir(store_root)
    artifacts <- e2e_case_artifact_dir("kit438-coregulation-click")
    app <- shinytest2::AppDriver$new(app_dir = app_dir, name = "kit438-coregulation", load_timeout = 240000L, timeout = 60000L,
        width = 1440L, height = 1100L)
    withr::defer(app$stop())
    app$wait_for_js("(function(){var el=document.getElementById('co-grid');if(!el)return false;var gd=el._fullLayout?el:el.querySelector('.js-plotly-plot');return !!(gd&&gd._fullLayout&&gd._fullLayout.xaxis3&&gd.data&&gd.data.length>0);})()",
        timeout = 120000L)
    # Gene 8 is the first glyph of the cell "both higher" (top right: the third column, first row, axes 3): its RNA marker is at (1, 0.5).
    app$wait_for_idle(1500)
    result <- integrationCoregulation(k436CoregulationLayers())
    pair <- result$pairs$pair_id[result$pairs$protein_id == k436ProteinId(8L)]
    table <- integrationCoregulationTable(result, k436CoregulationLayers(), integrationGuiTexts())
    position <- k438Pixel(app, 3L, 1, 0.5)
    expect_length(position, 2L)
    k438Click(app, position)
    app$wait_for_js(sprintf("document.querySelector('[data-testid=\"integration-coregulation-details\"]').innerText.indexOf('%s')>=0",
        k436ProteinId(8L)), timeout = 20000L)
    details <- app$get_js("document.querySelector('[data-testid=\"integration-coregulation-details\"]').innerText")
    expect_match(details, k436ProteinId(8L), fixed = TRUE)
    expect_match(details, k436RnaId(8L), fixed = TRUE)
    expect_identical(as.integer(unlist(app$get_js("Shiny.shinyapp.$inputValues['co-table_rows_selected']"))), match(pair, table$id))
    app$get_screenshot(file.path(artifacts, "kit438-coregulation-click.png"))
    expect_true(file.exists(file.path(artifacts, "kit438-coregulation-click.png")))
})
