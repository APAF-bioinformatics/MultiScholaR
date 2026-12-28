# Messages, with Shiny's own notification script: none is hidden or delayed, errors stand above warnings above the
# rest, and the panel stands below the header and clear of the action bar, scrolling when it is tall.
library(testthat)

test_that("every message is shown at once, the serious ones first, clear of the action bar", {
    skip_if_not_installed("shinytest2")
    skip_on_cran()
    browser <- tryCatch(chromote::ChromoteSession$new(), error = function(e) NULL)
    skip_if(is.null(browser), "no browser")
    browser$close()
    ui <- shiny::fluidPage(
        shiny::tags$head(shiny::tags$style(shiny::HTML(appAccessibilityCss())),
            shiny::tags$script(shiny::HTML(appAccessibilityScript()))),
        shiny::div(class = "omic-bar", style = "position:fixed;top:600px;height:60px;width:100%", "bar"),
        shiny::actionButton("burst", "burst"))
    server <- function(input, output, session) {
        shiny::observeEvent(input$burst, {
            for (i in 1:12) shiny::showNotification(paste("plain", i), id = paste0("p", i), duration = 30)
            shiny::showNotification("careful", id = "w", type = "warning", duration = 30)
            shiny::showNotification("failed", id = "e", type = "error", duration = NULL)
        })
    }
    app <- shinytest2::AppDriver$new(shiny::shinyApp(ui, server), width = 1366, height = 768)
    on.exit(app$stop(), add = TRUE)
    app$click("burst")
    Sys.sleep(2)
    expect_equal(app$get_js(paste0("Array.from(document.querySelectorAll('.shiny-notification')).filter(function(n) {",
        " return n.getClientRects().length > 0; }).length")), 14)
    order <- app$get_js(paste0("Array.from(document.querySelectorAll('.shiny-notification')).sort(function(a, b) {",
        " return a.getBoundingClientRect().top - b.getBoundingClientRect().top; }).slice(0, 2)",
        ".map(function(n) { return n.id.replace('shiny-notification-', ''); }).join(',')"))
    expect_identical(order, "e,w")
    panel <- "document.getElementById('shiny-notification-panel')"
    expect_true(app$get_js(paste0(panel, ".getBoundingClientRect().bottom <= ",
        "document.querySelector('.omic-bar').getBoundingClientRect().top")))
    expect_true(app$get_js(paste0(panel, ".getBoundingClientRect().top >= 0 && ", panel, ".scrollHeight > ", panel,
        ".clientHeight")))
})
