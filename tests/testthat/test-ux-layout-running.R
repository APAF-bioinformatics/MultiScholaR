# While Run computes in the application's own process the browser says "Running"; it never stays after the answer.
library(testthat)

test_that("an accepted press shows Running until the server answers, also when it refuses or fails", {
    skip_if_no_e2e_browser()
    skip_if_not_installed("shinytest2")
    ui <- shiny::fluidPage(
        shiny::tags$head(shiny::tags$script(shiny::HTML(pressGuardScript())),
            shiny::tags$style(shiny::HTML(pageFrameCss()))),
        shiny::div(class = "tab-pane", shiny::div(class = "omic-next", "Next: press Run."),
            shiny::uiOutput("t-da_card"), shiny::actionButton("t-run_da_analysis", "Run"),
            shiny::div(role = "status")))
    server <- function(input, output, session) {
        said <- shiny::reactiveVal("Not done")
        output[["t-da_card"]] <- shiny::renderUI(shiny::tags$h3(said()))
        shiny::observeEvent(input[["t-run_da_analysis"]], {
            Sys.sleep(4)
            # the second press is refused with the words the card already holds: nothing is drawn again
            if (input[["t-run_da_analysis"]] == 1L) said("Refused")
        })
    }
    driver <- shinytest2::AppDriver$new(shiny::shinyApp(ui, server), name = "layout-running", load_timeout = 120000L)
    withr::defer(driver$stop())
    seen <- function() driver$get_js(paste0("[getComputedStyle(document.getElementById('t-da_card'), '::before').content, ",
        "getComputedStyle(document.querySelector('.omic-next')).visibility].join('|')"))
    driver$wait_for_js("!!document.querySelector('#t-da_card h3')", timeout = 60000L)
    for (press in 1:2) {
        driver$run_js("document.getElementById('t-run_da_analysis').click()")
        Sys.sleep(1)
        expect_match(seen(), "Running.*\\|hidden", info = press)
        # said once, as text in the page's status region, and gone with the mark
        expect_identical(driver$get_js("document.querySelector('[role=status]').textContent"),
            "Running. Other buttons are paused until it has finished.", info = press)
        driver$wait_for_js("!document.querySelector('.msr-pressed')", timeout = 30000L)
        expect_match(seen(), "^none\\|visible", info = press)
        expect_identical(driver$get_js("document.querySelector('[role=status]').textContent"), "", info = press)
        expect_identical(driver$get_js("document.querySelector('#t-da_card h3').textContent"), "Refused")
    }
})

test_that("earlier results that still hold stay Done after a refused run, and the refusal is said", {
    tab <- withDaRunState(shiny::reactiveValues(analysis_complete = TRUE, da_results_list = list(
        significant_counts = list(a = list(up = 1L, down = 2L)), da_q_val_thresh = 0.05)))
    bus <- shiny::reactiveValues()
    shiny::isolate({
        setDaRunState(tab, "refusal", list(reason = "The formula names no column", signature = daRunSignature(bus)))
        expect_identical(omicDaPageState(tab, bus, "The formula names no column."), "done")
        card <- omicDaCardText("done", tab, bus, omicGuiConfig("lipidomics")$da, list())
        expect_match(card$settings, "The last run was not done: The formula names no column.", fixed = TRUE)
        tab$analysis_complete <- FALSE
        expect_identical(omicDaPageState(tab, bus, "The formula names no column."), "refused")
    })
})

test_that("in a narrow window a message starts below the step list", {
    skip_if_no_e2e_browser()
    skip_if_not_installed("shinytest2")
    ui <- shiny::fluidPage(appAccessibilityHead(), shiny::div(class = "nav", style = "height: 250px;",
        shiny::tags$span(class = "omic-step-word", "Done")))
    server <- function(input, output, session) {
        shiny::showNotification(paste(rep("A long message that fills the panel.", 60L), collapse = " "), duration = NULL)
    }
    driver <- shinytest2::AppDriver$new(shiny::shinyApp(ui, server), name = "layout-narrow", load_timeout = 120000L,
        width = 420L, height = 700L)
    withr::defer(driver$stop())
    driver$wait_for_js("!!document.querySelector('.shiny-notification')", timeout = 60000L)
    Sys.sleep(1)
    gap <- driver$get_js(paste0("document.getElementById('shiny-notification-panel').getBoundingClientRect().top - ",
        "document.querySelector('.nav').getBoundingClientRect().bottom"))
    expect_gte(gap, 0)
})
