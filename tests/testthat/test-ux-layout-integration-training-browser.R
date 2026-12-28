# In a real browser: while an in-process training holds R, the line at the top and the bar of the Model page both say
# that the model is training; the finished and refused states replace it, and a press the server leaves unanswered
# gives the page back as it was. The server is a stand-in that draws the bar as the Model tab does.

intTrainingApp <- function(env = parent.frame()) {
    root <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
    dir <- withr::local_tempdir(.local_envir = env)
    writeLines(c(
        sprintf("suppressMessages(pkgload::load_all(%s, export_all = TRUE, helpers = FALSE, quiet = TRUE))", deparse(root)),
        "steps <- data.frame(value = c('model', 'results', 'record'), word = c('Do this now', 'Done', 'Done'),",
        "    state = c('now', 'done', 'done'), n = 3:5)",
        "ui <- shiny::fluidPage(shinyjs::useShinyjs(), shiny::div(class = 'integration-page',",
        "    omicPageFrameUi(shiny::NS('m'), list(omic = 'Integration', experiment = 'demo', folder = '/tmp/demo'),",
        "        list(text = 'Next: press Train the model.'), steps),",
        "    shiny::tabsetPanel(shiny::tabPanel('Model', mod_integration_model_ui('m'), value = 'model'),",
        "        shiny::tabPanel('Results', value = 'results'), shiny::tabPanel('Record', value = 'record'))))",
        "server <- function(input, output, session) {",
        "    end <- shiny::reactiveVal(list(state = 'ready', text = 'Not trained with these settings yet.'))",
        "    output[['m-bar_status']] <- shiny::renderUI(do.call(omicBarStatusUi, end()))",
        "    shiny::observeEvent(input[['m-run']], {",
        "        Sys.sleep(6)",
        "        if (input[['m-run']] == 1) end(list(state = 'done', text = 'The model is trained.'))",
        "        if (input[['m-run']] == 2) end(list(state = 'refused', text = 'The training failed.'))",
        "    })",
        "}",
        "shiny::shinyApp(ui, server)"), file.path(dir, "app.R"))
    dir
}

test_that("the Model page says it is training in both places until the training ends", {
    skip_if_no_e2e_browser()
    skip_on_cran()
    app <- shinytest2::AppDriver$new(app_dir = intTrainingApp(), name = "integration-training", load_timeout = 300000L,
        timeout = 60000L, width = 1366L, height = 768L)
    withr::defer(app$stop())
    layout <- integrationLayoutTexts()
    # What is shown, not what is in the page: innerText leaves hidden elements out.
    bar <- function() app$get_js("document.querySelector('.omic-status').innerText.replace(/\\s+/g, ' ')")
    top <- function() app$get_js(paste0("Array.from(document.querySelectorAll('.omic-next')).filter(function(e) { ",
        "return e.offsetParent !== null; }).map(function(e) { ",
        "return e.innerText; }).join(' ').replace(/\\s+/g, ' ')"))
    app$wait_for_js("document.querySelector('.omic-status').innerText.indexOf('Not trained') > -1", timeout = 60000L)
    word <- function(tab) app$get_js(sprintf("document.querySelector('a[data-value=%s] .omic-step-word').textContent", tab))
    app$wait_for_js("!!document.querySelector('a[data-value=record] .omic-step-word')", timeout = 30000L)
    after <- c("The model is trained.", "The training failed.", "The training failed.")
    for (i in seq_along(after)) {
        app$run_js("document.getElementById('m-run').disabled = false; document.getElementById('m-run').click()")
        Sys.sleep(2)
        expect_match(bar(), layout[["model_bar_training"]], fixed = TRUE, info = paste("press", i))
        expect_false(grepl("Not trained|is trained|failed", bar()), info = paste("press", i))
        expect_match(top(), layout[["model_training_line"]], fixed = TRUE, info = paste("press", i))
        expect_false(grepl("Next:", top(), fixed = TRUE), info = paste("press", i))
        expect_identical(c(word("results"), word("record")), c("Out of date", "Out of date"), info = paste("press", i))
        app$wait_for_js("!document.querySelector('.integration-training-line')", timeout = 30000L)
        Sys.sleep(1)
        expect_match(bar(), after[[i]], fixed = TRUE, info = paste("press", i))
        expect_false(grepl(layout[["model_bar_training"]], bar(), fixed = TRUE), info = paste("press", i))
        expect_match(top(), "Next: press Train the model.", fixed = TRUE, info = paste("press", i))
        expect_identical(c(word("results"), word("record")), c("Done", "Done"), info = paste("press", i))
    }
})
