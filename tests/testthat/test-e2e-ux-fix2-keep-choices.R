library(testthat)

# The builder's dropdowns in a real browser, by value: the real server refresh (`registerOmicsDesignSelectionInputs()`)
# and the real browser half (`omicsDesignKeepChoices()`), in a small app. After every change the value each box shows is
# compared with the value the server holds.

.uxk_app <- function() {
  boxes <- c("contrast_group1", "contrast_group2", "factor1_select", "factor2_select", "factor3_select")
  runs <- c("sample_to_rename", "selected_runs", "samples_to_transform", "tech_rep_samples", "samples_to_remove")
  ui <- shiny::fluidPage(omicsDesignKeepChoices(shiny::tagList(
    lapply(boxes, function(id) shiny::selectInput(id, id, choices = c(""))),
    shiny::selectizeInput("sample_to_rename", "rename", choices = NULL),
    lapply(runs[-1L], function(id) shiny::selectizeInput(id, id, choices = NULL, multiple = TRUE)))),
    shiny::textInput("cmd", "cmd"), shiny::verbatimTextOutput("echo"))
  package <- normalizePath(testthat::test_path("..", ".."))
  server <- function(input, output, session) {
    pkgload::load_all(package, export_all = FALSE, helpers = FALSE, attach_testthat = FALSE, quiet = TRUE)
    ids <- c("contrast_group1", "contrast_group2", "factor1_select", "factor2_select", "factor3_select",
      "sample_to_rename", "selected_runs", "samples_to_transform", "tech_rep_samples", "samples_to_remove")
    design <- function(runs) data.frame(Run = runs, group = rep_len(c("KO", "WT", "XX"), length(runs)))
    state <- list(design_matrix = shiny::reactiveVal(design(c("a", "b", "c"))),
      removed_samples = shiny::reactiveVal(character(0)), factors = shiny::reactiveVal(c("KO", "WT", "XX")),
      groups = shiny::reactiveVal(c("KO", "WT", "XX")), tech_rep_selection_clear = shiny::reactiveVal(FALSE),
      selected_runs_clear = shiny::reactiveVal(FALSE), selections_reset = shiny::reactiveVal(FALSE),
      factor_selects_clear = shiny::reactiveVal(FALSE))
    asNamespace("MultiScholaR")$registerOmicsDesignSelectionInputs(input, session, state)
    labels <- function(groups) {
      state$factors(groups)
      state$groups(groups)
      state$design_matrix(data.frame(Run = state$design_matrix()$Run,
        group = rep_len(groups, nrow(state$design_matrix()))))
    }
    shiny::observeEvent(input$cmd, {
      switch(sub(" .*", "", input$cmd),
        add = labels(c("KO", "WT", "XX", "ZZ")),
        remove = labels(c("KO", "WT", "ZZ")),
        rename = labels(c("KO", "WT2", "ZZ")),
        drop = state$design_matrix(data.frame(Run = c("a", "c"), group = c("KO", "WT2"))),
        import = {
          state$selections_reset(TRUE)
          state$design_matrix(data.frame(Run = c("a", "c", "d"), group = c("KO", "WT2", "ZZ")))
        })
    }, ignoreInit = TRUE)
    output$echo <- shiny::renderText(paste(ids, vapply(ids, function(id) paste(input[[id]], collapse = ","), ""),
      sep = "=", collapse = ";"))
  }
  shiny::shinyApp(ui, server)
}

test_that("UXK: a refresh keeps a choice that is still offered and empties one that is not", {
  skip_if_no_e2e_browser()
  app <- shinytest2::AppDriver$new(.uxk_app(), name = "uxk", load_timeout = 180000L, timeout = 60000L)
  withr::defer(app$stop())
  ids <- c("contrast_group1", "contrast_group2", "factor1_select", "factor2_select", "factor3_select",
    "sample_to_rename", "selected_runs", "samples_to_transform", "tech_rep_samples", "samples_to_remove")
  settle <- function() {
    Sys.sleep(1)
    app$wait_for_idle(duration = 1000)
  }
  # both ends, as one string: what each box shows and what the server holds
  expect_values <- function(label, ...) {
    want <- stats::setNames(rep("", length(ids)), ids)
    given <- c(...)
    want[names(given)] <- given
    # both ends are read until they show what is expected, or the time is up
    read <- function() {
      browser <- vapply(ids, function(id) paste(unlist(app$get_js(sprintf(
        "[].concat(document.getElementById('%s').selectize.getValue())", id))), collapse = ","), "")
      shown <- app$get_js("document.getElementById('echo').textContent")
      echo <- strsplit(shown, ";", fixed = TRUE)[[1L]]
      list(browser = browser, shown = shown,
        server = stats::setNames(sub("^[^=]*=", "", echo), sub("=.*$", "", echo))[ids])
    }
    both <- e2e_read_until(read, function(x) identical(x$browser, want) && identical(x$server, want), 30000L)
    browser <- both$browser
    shown <- both$shown
    server <- both$server
    if (!nzchar(shown)) {
      logs <- as.data.frame(app$get_logs())
      cat("UXK", label, "| nothing from the server; app log:\n", paste(utils::tail(logs$message, 30L), collapse = "\n"), "\n")
    }
    cat("UXK", label, "| browser:", paste(ids, browser, sep = "=", collapse = " "), "\n")
    expect_identical(browser, want, info = label)
    expect_identical(server, want, info = label)
  }
  pick <- function(id, ...) app$run_js(sprintf("document.getElementById('%s').selectize.setValue(%s);", id,
    jsonlite::toJSON(c(...), auto_unbox = length(c(...)) == 1L)))
  change <- function(what) {
    app$set_inputs(cmd = what, wait_ = FALSE)
    settle()
  }
  cat("UXK shiny", as.character(utils::packageVersion("shiny")), "\n")
  # the server loads the package first: the first change waits for its first output
  for (attempt in 1:120) {
    if (nzchar(app$get_js("document.getElementById('echo').textContent"))) break
    Sys.sleep(2)
  }
  settle()
  expect_values("untouched, first refresh")
  change("add")
  expect_values("untouched, choices changed")

  # none of these is the first of its list
  pick("contrast_group1", "WT")
  pick("contrast_group2", "XX")
  pick("factor1_select", "WT")
  pick("sample_to_rename", "b")
  pick("selected_runs", "b", "c")
  settle()
  change("add 2")
  kept <- c(contrast_group1 = "WT", contrast_group2 = "XX", factor1_select = "WT", sample_to_rename = "b",
    selected_runs = "b,c")
  expect_values("picked, same choices again", kept)
  change("remove")
  expect_values("XX removed", replace(kept, "contrast_group2", ""))
  change("rename")
  expect_values("WT renamed to WT2", replace(kept, c("contrast_group1", "contrast_group2", "factor1_select"), ""))
  pick("contrast_group1", "ZZ")
  pick("contrast_group2", "WT2")
  settle()
  change("drop")
  expect_values("sample b gone, the groups unchanged", contrast_group1 = "ZZ",
    contrast_group2 = "WT2", selected_runs = "c")
  change("import")
  expect_values("imported: the sample boxes are emptied, a comparison still offered stays", contrast_group1 = "ZZ",
    contrast_group2 = "WT2")
})
