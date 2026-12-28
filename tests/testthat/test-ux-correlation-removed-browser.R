library(testthat)

# Proteomics with RUV in a real browser: normalise with one unwanted factor, apply a correlation filter that would take a
# whole group, answer the question, then Reset.

.ucr_app <- function(dir) {
  package <- normalizePath(testthat::test_path("..", ".."))
  writeLines(c(
    "library(shiny)",
    # the fixtures' files are found from the package's folder
    sprintf("setwd(%s)", deparse(package)),
    sprintf("package <- %s", deparse(package)),
    "pkgload::load_all(package, export_all = TRUE, helpers = TRUE, attach_testthat = TRUE, quiet = TRUE)",
    "for (e in parse(file.path(package, 'tests', 'testthat', 'test-ux-correlation-removed.R'))) {",
    "  if (is.call(e) && identical(e[[1L]], as.name('<-')) && identical(e[[2L]], as.name('ucrGroupThreshold'))) eval(e)",
    "}",
    # the fixture's temporary folder and saved states last as long as the app
    "fixture <- protNormCoreOwner(globalenv())",
    "fixture$manager$setWorkflowType('LFQ')",
    "workflow <- do.call(reactiveValues, as.list(fixture$workflow))",
    "ui <- fluidPage(shinyjs::useShinyjs(), mod_prot_norm_ui('norm'), actionButton('ask', 'ask'), textOutput('facts'))",
    "server <- function(input, output, session) {",
    "  mod_prot_norm_server('norm', workflow, fixture$paths, 'proteomics', 'core')",
    "  output$facts <- renderText({",
    "    req(input$ask)",
    "    isolate(withDIAStateScope(fixture$manager, function() {",
    "      object <- fixture$manager$getState()",
    "      threshold <- tryCatch(ucrGroupThreshold(object, suppressWarnings(suppressMessages(pearsonCorForSamplePairs(",
    "        object, tech_rep_remove_regex = 'pool', correlation_group = 'group'))))$threshold, error = function(e) NA)",
    "      paste(fixture$manager$current_state, format(threshold, digits = 15), input$ask, sep = '|')",
    "    }))",
    "  })",
    "}",
    "shinyApp(ui, server)"), file.path(dir, "app.R"))
  dir
}

test_that("UCR: proteomics with RUV, the question, the list and Reset in a browser", {
  skip_if_no_e2e_browser()
  dir <- withr::local_tempdir()
  app <- shinytest2::AppDriver$new(.ucr_app(dir), name = "ucr", load_timeout = 600000L, timeout = 600000L,
    height = 1200, width = 1600)
  withr::defer(app$stop())
  text <- function(js) paste(as.character(app$get_js(js)), collapse = " ")
  notes <- function() text("Array.from(document.querySelectorAll('.shiny-notification')).map(e => e.innerText).join(' | ')")
  click <- function(id) app$run_js(sprintf("document.getElementById('%s').click()", id))
  asked <- 0L
  facts <- function() {
    asked <<- asked + 1L
    click("ask")
    tryCatch(app$wait_for_js(sprintf("document.getElementById('facts').innerText.endsWith('|%d')", asked),
      timeout = 240000L), error = function(e) {
      message("UCR page: ", text("document.body.innerText"))
      message("UCR logs: ", paste(utils::tail(format(app$get_logs()), 80L), collapse = "\n"))
      stop(e)
    })
    strsplit(text("document.getElementById('facts').innerText"), "|", fixed = TRUE)[[1L]]
  }
  settle <- function() {
    Sys.sleep(3)
    app$wait_for_idle(duration = 3000, timeout = 600000L)
  }
  settle()
  # the page's own controls, clicked as a user does
  radio <- function(id, value) app$run_js(sprintf("document.querySelector(\"input[name='%s'][value='%s']\").click()", id, value))
  radio("norm-ruv_design", "groups_all_features")
  settle()
  radio("norm-ruv_k_rule", "user")
  settle()
  app$run_js("var k = $('#norm-ruv_k_user'); k.val(1); k.trigger('change')")
  settle()
  message("UCR design: ", text(paste0("[document.querySelector(\"input[name='norm-ruv_design']:checked\").value,",
    "document.querySelector(\"input[name='norm-ruv_k_rule']:checked\").value]")))
  click("norm-run_normalization")
  settle()
  state <- facts()
  message("UCR after normalisation: ", state[[1L]], " | ", notes())
  expect_identical(state[[1L]], "ruv_corrected")
  threshold <- as.numeric(state[[2L]])
  expect_false(is.na(threshold))
  # the filter's controls and results are on their own tab; Shiny draws them when it is open
  app$run_js("document.querySelector('a[data-value=\"Correlation Filtering\"]').click()")
  settle()
  app$set_inputs(`norm-min_pearson_correlation_threshold` = threshold, allow_no_input_binding_ = TRUE, wait_ = FALSE)
  settle()
  click("norm-apply_correlation_filter")
  app$wait_for_js("!!document.getElementById('norm-confirm_correlation_loss')", timeout = 600000L)
  expect_match(text("document.querySelector('.modal-body').innerText"), "every sample of group", fixed = TRUE)
  expect_identical(facts()[[1L]], "ruv_corrected")
  click("norm-confirm_correlation_loss")
  settle()
  expect_identical(facts()[[1L]], "correlation_filtered")
  listed <- function() text("document.getElementById('norm-correlation_removed_samples').innerText")
  expect_match(listed(), "Removed [0-9]+ samples?: ")
  app$run_js("document.querySelectorAll('.shiny-notification-close').forEach(e => e.click())")
  click("norm-reset_normalization")
  settle()
  expect_no_match(listed(), "Removed|Samples left")
  expect_no_match(notes(), "Error")
})
