# Escape in the organism-choice window and the two TMT channel windows does exactly what Cancel does (checklist
# "Import", G5-09): the app's own page script presses the button, so the same input arrives. No file is read.
library(testthat)

importEscapeWindows <- function() {
    ns <- shiny::NS(NULL)
    column <- list(column = "Abundance: 126", file = "a.txt", reason = "no sample name", rows_with_values = 2L, rows = 3L)
    list(
        organism = list(button = "cancel_organism", modal = buildProtImportOrganismSelectionModal(ns, data.frame(),
            prepareChoices = function(distribution) list(choices = c("Homo sapiens" = "9606"), selectedTaxon = "9606"))),
        repeats = list(button = "tmt_cancel_channels", modal = buildProtImportChannelModal(
            list(columns = list(), repeated_plexes = c("F1", "F2")), ns)),
        channels = list(button = "tmt_cancel_channels", modal = buildProtImportChannelModal(
            list(columns = list(column), unnamed = 0L, can_keep = FALSE, can_drop = TRUE), ns)))
}

test_that("each of the three windows marks its Cancel button for Escape", {
    for (window in importEscapeWindows()) {
        html <- as.character(window$modal)
        button <- regmatches(html, regexpr(sprintf('<button[^>]*id="%s"[^>]*>', window$button), html))
        expect_length(button, 1L)
        expect_match(button, "msr-cancel", fixed = TRUE)
    }
})

test_that("Escape and a click on Cancel send the same input in the browser", {
    skip_if_no_e2e_browser()
    windows <- importEscapeWindows()
    head <- appAccessibilityHead()
    app <- shiny::shinyApp(
        ui = shiny::fluidPage(head, shiny::textOutput("pressed")),
        server = function(input, output, session) {
            shiny::observeEvent(input$open, shiny::showModal(windows[[input$open$name]]$modal))
            # Each window draws a new button that counts from 0, so the presses are counted here.
            presses <- shiny::reactiveVal(0L)
            for (button in c("cancel_organism", "tmt_cancel_channels")) local({
                id <- button
                shiny::observeEvent(input[[id]], {
                    presses(presses() + 1L)
                    shiny::removeModal()
                })
            })
            output$pressed <- shiny::renderText(paste(presses()))
        })
    driver <- shinytest2::AppDriver$new(app, timeout = 60000L, load_timeout = 120000L)
    on.exit(driver$stop(), add = TRUE)
    presses <- 0L
    for (name in names(windows)) {
        button <- windows[[name]]$button
        for (way in c("escape", "click")) {
            driver$run_js(sprintf("Shiny.setInputValue('open', {name: '%s', at: Math.random()}, {priority: 'event'})", name))
            driver$wait_for_js(sprintf("document.querySelector('#shiny-modal #%s') !== null", button))
            Sys.sleep(1)
            driver$run_js(if (way == "click") sprintf("document.getElementById('%s').click()", button) else
                "document.getElementById('shiny-modal').dispatchEvent(new KeyboardEvent('keydown', {key: 'Escape', bubbles: true}))")
            driver$wait_for_js("document.getElementById('shiny-modal') === null")
            presses <- presses + 1L
            driver$wait_for_idle()
            expect_identical(driver$get_value(output = "pressed"), paste(presses), info = paste(name, way))
        }
    }
})
