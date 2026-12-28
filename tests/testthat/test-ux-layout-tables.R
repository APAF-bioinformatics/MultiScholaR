# The shared style and script on a wide table with buttons: readable in both themes and scrolled with the keyboard. And
# every Cancel button is the one Escape presses.
library(testthat)

test_that("every button labelled Cancel carries the class msr-cancel", {
    skip_if_not(dir.exists("../../R"), "the package source is not here")
    bad <- character()
    walk <- function(x, file) {
        if (!is.call(x) && !is.pairlist(x) && !is.expression(x)) return(invisible())
        if (is.call(x) && grepl("(^|::)actionButton$", paste(deparse(x[[1L]]), collapse = "")) &&
            any(vapply(as.list(x)[-1L], identical, logical(1), "Cancel")) &&
            !grepl("msr-cancel", paste(deparse(x[["class"]]), collapse = ""), fixed = TRUE)) {
            bad <<- c(bad, paste(basename(file), paste(deparse(x), collapse = " ")))
        }
        for (part in as.list(x)) if (!missing(part)) walk(part, file)
    }
    for (file in list.files("../../R", "[.]R$", full.names = TRUE)) walk(parse(file), file)
    expect_identical(bad, character())
})

test_that("a table's buttons and page numbers can be read, and its sideways scroll is reached with Tab", {
    skip_if_no_e2e_browser()
    skip_if_not_installed("shinytest2")
    scan <- new.env()
    sys.source(test_path("helper-ux-fix2-scan.R"), envir = scan)
    # the application's own style sheets, taken from the page app_ui() builds, with the shared one
    page <- htmltools::renderTags(app_ui(NULL))
    whole <- paste(page$head, page$html)
    styles <- regmatches(whole, gregexpr("<style[^>]*>.*?</style>", whole))[[1L]]
    expect_gt(length(styles), 1L)
    # one column coloured as the application colours cells: with its own text colour
    app <- shiny::shinyApp(shiny::fluidPage(shiny::tags$head(shiny::HTML(paste(styles, collapse = "\n"))),
        appAccessibilityHead(), shiny::div(class = "content-wrapper", DT::DTOutput("t"))),
        function(input, output, session) {
            output$t <- DT::renderDT(DT::formatStyle(DT::datatable(
                as.data.frame(matrix(seq_len(2000L) + 0.5, 50L, 40L)), extensions = "Buttons",
                options = list(dom = "Bfrtip", buttons = c("copy", "csv", "excel"), scrollX = TRUE,
                    pageLength = 10L)), "V1", backgroundColor = "#fff3cd", color = "#1a1a1a"), server = FALSE)
        })
    driver <- shinytest2::AppDriver$new(app, name = "layout-tables", load_timeout = 120000L, width = 900L,
        height = 700L)
    withr::defer(driver$stop())
    driver$wait_for_js("!!document.querySelector('.dataTables_scrollBody[tabindex=\"0\"][aria-label]')",
        timeout = 60000L)
    for (theme in c("light", "dark")) {
        driver$run_js(sprintf("document.body.classList.toggle('dark-mode', %s)", tolower(theme == "dark")))
        Sys.sleep(1)
        expect_identical(scan$uxfScanColours(driver, "table", theme), "", info = theme)
        # with the pointer on a button
        at <- driver$get_js(paste0("(function() { var r = document.querySelector('button.dt-button')",
            ".getBoundingClientRect(); return [r.x + r.width / 2, r.y + r.height / 2]; })()"))
        driver$get_chromote_session()$Input$dispatchMouseEvent(type = "mouseMoved", x = at[[1L]], y = at[[2L]])
        Sys.sleep(1)
        expect_identical(scan$uxfScanColours(driver, "table hovered", theme), "", info = paste(theme, "hover"))
    }
})
