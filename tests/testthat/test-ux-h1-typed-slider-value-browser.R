# H1: a number typed beside a slider is the value a step runs with, also when its button is clicked at once or Enter is
# pressed. The page carries the package's own slider script and number box.

test_that("a typed number is used by a button clicked at once; text that is no number runs with the value shown", {
    skip_if_no_e2e_browser()
    skip_on_cran()
    ui <- shiny::fluidPage(
        shiny::tags$head(shiny::tags$script(shiny::HTML(omicSliderNumberScript()))),
        omicSliderWithNumber(shiny::sliderInput("cut", "Cutoff", min = 1, max = 50, value = 1, step = 1)),
        shiny::actionButton("apply", "Apply"), shiny::textOutput("used"))
    server <- function(input, output, session) {
        used <- shiny::reactiveVal(character())
        shiny::observeEvent(input$apply, used(c(used(), format(input$cut))))
        output$used <- shiny::renderText(paste(used(), collapse = " "))
    }
    app <- shinytest2::AppDriver$new(shiny::shinyApp(ui, server), name = "h1-slider", load_timeout = 60000)
    withr::defer(app$stop())
    app$wait_for_js("!!document.querySelector('input.slider-number') && !!$('#cut').data('ionRangeSlider')", timeout = 20000)
    cdp <- app$get_chromote_session()
    type <- function(text) app$run_js(sprintf(
        "var box = document.querySelector('input.slider-number'); box.focus(); box.select(); document.execCommand('delete'); %s true",
        if (nzchar(text)) sprintf("document.execCommand('insertText', false, '%s');", text) else ""))
    click <- function() {
        at <- app$get_js("(function(){var r=document.getElementById('apply').getBoundingClientRect(); return [r.x+r.width/2, r.y+r.height/2]})()")
        for (event in c("mousePressed", "mouseReleased")) cdp$Input$dispatchMouseEvent(type = event, x = at[[1L]],
            y = at[[2L]], button = "left", clickCount = 1)
    }
    enter <- function() for (event in c("keyDown", "keyUp")) cdp$Input$dispatchKeyEvent(type = event, key = "Enter",
        code = "Enter", windowsVirtualKeyCode = 13, text = if (event == "keyDown") "\r" else "")
    shown <- function() app$get_js("document.querySelector('input.slider-number').value")
    used <- function(n) {
        app$wait_for_js(sprintf("document.getElementById('used').textContent.trim().split(' ').filter(Boolean).length === %d", n), timeout = 20000)
        strsplit(trimws(app$get_js("document.getElementById('used').textContent")), " ")[[1L]][[n]]
    }
    type("30"); click()
    expect_identical(used(1L), "30")
    type("12"); enter(); click()
    expect_identical(used(2L), "12")
    type("500"); click()
    expect_identical(used(3L), "50")
    expect_identical(shown(), "50")
    type(""); click()
    expect_identical(used(4L), "50")
    expect_identical(shown(), "50")
})
