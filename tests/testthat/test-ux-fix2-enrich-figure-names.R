# UX review G5-12: the interactive figures have a name a screen reader can say; they still grow with their box.
library(testthat)

test_that("the enrichment and co-regulation figures are named and say where their values are", {
    for (html in list(as.character(mod_omic_enrich_ui("e", omicGuiConfig("proteomics")$enrichment)),
        as.character(mod_integration_coregulation_ui("c")))) {
        html <- paste(html, collapse = "")
        expect_match(html, "aria-label=\"Figure: [^\"]*The values are in the table below the figure\\.\"")
    }
})

test_that("the enrichment page's markup holds no random part", {
    # Shiny numbers its tab sets at random; those numbers are left out, as in the other captures of a page.
    page <- function() gsub("(data-tabsetid=\"|#?tab-)[0-9]+", "\\1N",
        paste(as.character(mod_omic_enrich_ui("e", omicGuiConfig("proteomics")$enrichment)), collapse = ""))
    withr::with_seed(1, first <- page())
    withr::with_seed(2, second <- page())
    expect_identical(first, second)
})

test_that("in the browser, each enrichment figure grows when its box is dragged larger", {
    skip_if_no_e2e_browser()
    ui <- shiny::fluidPage(mod_omic_enrich_ui("e", omicGuiConfig("proteomics")$enrichment))
    server <- function(input, output, session) {
        figure <- function() plotly::plot_ly(x = 1:3, y = 1:3, type = "scatter", mode = "markers")
        output[["e-gprofiler_plot"]] <- plotly::renderPlotly(figure())
        output[["e-clusterprofiler_plot"]] <- plotly::renderPlotly(figure())
    }
    environment(server) <- new.env(parent = globalenv())
    app <- shinytest2::AppDriver$new(shiny::shinyApp(ui, server), width = 1400, height = 1400, load_timeout = 60000)
    withr::defer(app$stop())
    for (service in c("gprofiler2", "clusterprofiler")) {
        id <- if (service == "gprofiler2") "e-gprofiler_plot" else "e-clusterprofiler_plot"
        app$run_js(sprintf("$('a[data-value=\"%s\"]').tab('show');", service))
        app$wait_for_js(sprintf("document.querySelector('#%s .main-svg') !== null && document.querySelector('#%s').offsetHeight > 0",
            id, id), timeout = 60000)
        app$wait_for_idle()
        height <- function() app$get_js(sprintf("document.querySelector('#%s .main-svg').getBoundingClientRect().height", id))
        before <- height()
        handle <- app$get_js(sprintf(paste("(function(){var p = document.getElementById('%s');",
            "var h = p.parentElement.querySelector('.ui-resizable-s') || p.querySelector('.ui-resizable-s');",
            "h.scrollIntoView({block: 'center'}); var r = h.getBoundingClientRect();",
            "return [r.left + r.width / 2, r.top + r.height / 2];})()"), id))
        mouse <- app$get_chromote_session()$Input$dispatchMouseEvent
        x <- handle[[1L]]
        y <- handle[[2L]]
        mouse(type = "mouseMoved", x = x, y = y)
        mouse(type = "mousePressed", x = x, y = y, button = "left", clickCount = 1)
        for (step in seq(20, 200, by = 20)) mouse(type = "mouseMoved", x = x, y = y + step, button = "left", buttons = 1)
        mouse(type = "mouseReleased", x = x, y = y + 200, button = "left", clickCount = 1)
        Sys.sleep(2)
        app$wait_for_idle()
        expect_gt(height(), before + 150, label = paste(service, "drawing height after the drag"))
    }
})
