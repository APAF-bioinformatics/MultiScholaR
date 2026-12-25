# KIT-382: in the desktop app Browse opens the system's own file or folder window (window.msrShell.choosePath, exposed by
# packaging/electron/preload.js) and the chosen path goes into KIT-380's path box. The page script is chooserShellScript(),
# in the head of app_ui. (1) Every shinyFiles button in R/ has a path box the script's pairing rule finds. (2) A browser test
# of the real script against a fake window.msrShell. These tests fail on the base (the script function does not exist).

# ---- (1) The pairing rule against every chooser in R/ ------------------------------------------------------------------

# The rule of chooserShellScript(): `<id>_typed`, else `<id without _file>_typed`, else, for browse_dir, `project_dir`.
k382BoxFor <- function(id, boxes) {
  candidates <- c(paste0(id, "_typed"), if (grepl("_file$", id)) paste0(sub("_file$", "", id), "_typed"),
    if (identical(id, "browse_dir")) "project_dir")
  hit <- intersect(candidates, boxes)
  if (length(hit) > 0L) hit[[1L]] else NA_character_
}

k382Matches <- function(text, pattern, group) {
  found <- regmatches(text, gregexpr(pattern, text, perl = TRUE))[[1L]]
  vapply(found, function(one) sub(pattern, group, one, perl = TRUE), character(1L), USE.NAMES = FALSE)
}

test_that("KIT-382: the page script's rule is the one this test applies", {
  script <- chooserShellScript()
  for (fragment in c("id + '_typed'", "/_file$/", "id === 'browse_dir'", "'project_dir'", "closest('.shinyFiles, .shinyDirectories')")) {
    expect_true(grepl(fragment, script, fixed = TRUE), info = fragment)
  }
  expect_false(grepl("HTML(", script, fixed = TRUE))
  expect_true(grepl(chooserShellNoticeText(), script, fixed = TRUE))
})

test_that("KIT-382: every shinyFiles button in R/ has a path box that the script finds", {
  sources <- testthat::test_path("..", "..", "R")
  skip_if_not(dir.exists(sources), "the R/ sources are not part of the installed package")
  files <- list.files(sources, pattern = "[.]R$", full.names = TRUE)
  text <- vapply(files, function(file) paste(readLines(file, warn = FALSE), collapse = "\n"), character(1L))
  button_pattern <- "shinyFiles::shiny(?:Files|Dir)Button\\(\\s*(?:id\\s*=\\s*)?(?:ns\\()?(?:paste0\\(slot,\\s*)?\"([^\"]+)\""
  box_pattern <- "chooserPathInput\\(ns,\\s*(?:paste0\\(slot,\\s*)?\"([^\"]+)\""
  button_ids <- unlist(lapply(text, function(one) {
    ids <- k382Matches(one, button_pattern, "\\1")
    slot <- grepl("paste0\\(slot", regmatches(one, gregexpr(button_pattern, one, perl = TRUE))[[1L]])
    ifelse(slot, paste0("assay1", ids), ids)
  }), use.names = FALSE)
  box_ids <- unlist(lapply(text, function(one) {
    ids <- k382Matches(one, box_pattern, "\\1")
    slot <- grepl("paste0\\(slot", regmatches(one, gregexpr(box_pattern, one, perl = TRUE))[[1L]])
    ifelse(slot, paste0("assay1", ids), ids)
  }), use.names = FALSE)
  # The setup window writes these two boxes with a label of their own.
  box_ids <- c(box_ids, "project_dir", "browse_earlier_typed")
  # 12 buttons today: five proteomics imports, the design folder and FASTA, the checkpoint, the DA session, the feature
  # table import and the wide design import's folder, and the project folder. A new chooser needs a box the rule finds.
  expect_gte(length(button_ids), 12L)
  expect_true("browse_dir" %in% button_ids)
  found <- vapply(button_ids, k382BoxFor, character(1L), boxes = box_ids)
  expect_false(anyNA(found), info = paste("no box for:", paste(button_ids[is.na(found)], collapse = ", ")))
})

# ---- (2) The page script in a browser ----------------------------------------------------------------------------------

skip_if_no_e2e_browser()

k382AppFunction <- local({
  app_project_dir <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
  function() {
    setwd(app_project_dir)
    options(multischolar.test_mode = TRUE)
    pkgload::load_all(export_all = FALSE, helpers = FALSE, attach_testthat = FALSE)
    box <- function(id) MultiScholaR:::chooserPathInput(shiny::NS(NULL), id)
    roots <- c(Home = tempdir())
    ui <- shiny::fluidPage(
      shiny::tags$head(shiny::tags$script(shiny::HTML(MultiScholaR:::chooserShellScript()))),
      # A file chooser (`x` -> `x_typed`), a file chooser named `x_file` (-> `x_typed`), the project folder pair, and a folder
      # chooser (`x` -> `x_typed`); then a chooser added after the page loaded.
      shinyFiles::shinyFilesButton("pick", "Pick", "Select File", multiple = FALSE), box("pick_typed"),
      shinyFiles::shinyFilesButton("alt_file", "Alt", "Choose Data File", multiple = FALSE), box("alt_typed"),
      shinyFiles::shinyDirButton("browse_dir", "Browse", "Select Project Output Directory"), shiny::textInput("project_dir", "Dir"),
      shinyFiles::shinyDirButton("folder_pick", "Folder", "Choose a directory"), box("folder_pick_typed"),
      shiny::actionButton("open_late", "Open late")
    )
    server <- function(input, output, session) {
      shinyFiles::shinyFileChoose(input, "pick", roots = roots, session = session)
      shinyFiles::shinyFileChoose(input, "alt_file", roots = roots, session = session)
      shinyFiles::shinyDirChoose(input, "browse_dir", roots = roots, session = session)
      shinyFiles::shinyDirChoose(input, "folder_pick", roots = roots, session = session)
      picked <- MultiScholaR:::registerChooserFilePath(input, session, "pick", "pick_typed", roots, "tsv")
      alt <- MultiScholaR:::registerChooserFilePath(input, session, "alt_file", "alt_typed", roots, "tsv")
      shiny::observeEvent(input$open_late, shiny::showModal(shiny::modalDialog(
        shinyFiles::shinyFilesButton("late_pick", "Late", "Choose Late File", multiple = FALSE), box("late_pick_typed"))))
      shiny::exportTestValues(
        path = picked$path(), alt_path = alt$path(), project_dir = input$project_dir,
        folder_pick = input$folder_pick_typed, late = input$late_pick_typed
      )
    }
    shiny::shinyApp(ui, server)
  }
})

k382Driver <- shinytest2::AppDriver$new(
  app_dir = k382AppFunction, name = "kit382-chooser-shell", seed = 20261214L, timeout = 30000L, load_timeout = 120000L,
  options = list(multischolar.test_mode = TRUE, shiny.testmode = TRUE)
)
withr::defer(k382Driver$stop(), testthat::teardown_env())

k382Wait <- function(condition, seconds = 20) {
  started <- Sys.time()
  while (!isTRUE(tryCatch(condition(), error = function(e) FALSE)) && as.numeric(difftime(Sys.time(), started, units = "secs")) < seconds) {
    Sys.sleep(0.25)
  }
  isTRUE(tryCatch(condition(), error = function(e) FALSE))
}
k382Js <- function(code) k382Driver$get_js(code)
k382Export <- function(name) tryCatch(k382Driver$get_value(export = name), error = function(e) NULL)
k382Fake <- function(answer) {
  k382Driver$run_js(sprintf(paste0(
    "window.__requests = []; window.__answer = %s; window.msrShell = { choosePath: function(request) { ",
    "window.__requests.push(request); return Promise.resolve(window.__answer); } };"),
    jsonlite::toJSON(answer, auto_unbox = TRUE)))
}
k382Norm <- function(path) normalizePath(path, winslash = "/", mustWork = TRUE)

k382File <- tempfile(fileext = ".tsv")
writeLines("a\tb", k382File)
k382Folder <- tempfile("kit382dir")
dir.create(k382Folder)

test_that("KIT-382 (a): a chosen file fills the box, R takes it, the request is {kind, title, types}, and no shinyFiles window opens", {
  k382Fake(k382File)
  k382Driver$click(selector = "#pick")
  expect_true(k382Wait(function() nzchar(k382Js("document.getElementById('pick_typed').value"))))
  expect_true(k382Wait(function() identical(k382Export("path"), k382Norm(k382File))))
  expect_identical(k382Js("document.getElementById('pick_typed').value"), k382Norm(k382File))
  expect_identical(k382Js("JSON.stringify(window.__requests)"), "[{\"kind\":\"file\",\"title\":\"Select File\",\"types\":[\"tsv\"]}]")
  expect_equal(k382Js("document.querySelectorAll('.sF-modal').length"), 0)
})

test_that("KIT-382 (d): the other pairing forms and a chooser added after the page loaded", {
  # `x_file` -> `x_typed`
  k382Fake(k382File)
  k382Driver$click(selector = "#alt_file")
  expect_true(k382Wait(function() identical(k382Export("alt_path"), k382Norm(k382File))))
  expect_identical(k382Js("JSON.stringify(window.__requests)"), "[{\"kind\":\"file\",\"title\":\"Choose Data File\",\"types\":[\"tsv\"]}]")
  # the project folder: `browse_dir` -> `project_dir`, a folder request
  k382Fake(k382Folder)
  k382Driver$click(selector = "#browse_dir")
  expect_true(k382Wait(function() identical(k382Export("project_dir"), k382Folder)))
  expect_identical(k382Js("JSON.stringify(window.__requests)"), "[{\"kind\":\"folder\",\"title\":\"Select Project Output Directory\"}]")
  # a folder chooser: `x` -> `x_typed`
  k382Driver$click(selector = "#folder_pick")
  expect_true(k382Wait(function() identical(k382Export("folder_pick"), k382Folder)))
  # added after load: the listener is on the document
  k382Driver$click(selector = "#open_late")
  expect_true(k382Wait(function() k382Js("document.getElementById('late_pick') !== null")))
  k382Driver$click(selector = "#late_pick")
  expect_true(k382Wait(function() identical(k382Export("late"), k382Folder)))
  expect_equal(k382Js("document.querySelectorAll('.sF-modal').length"), 0)
})

test_that("KIT-382 (c): a rejecting shell shows the notice as plain text and changes nothing", {
  before <- k382Js("document.getElementById('pick_typed').value")
  k382Driver$run_js("window.msrShell = { choosePath: function() { return Promise.reject(new Error('no dialog')); } };")
  k382Driver$click(selector = "#pick")
  expect_true(k382Wait(function() k382Js("document.getElementById('msr-chooser-notice') !== null")))
  expect_identical(k382Js("document.getElementById('msr-chooser-notice').textContent"), chooserShellNoticeText())
  expect_equal(k382Js("document.getElementById('msr-chooser-notice').children.length"), 0)
  expect_identical(k382Js("document.getElementById('pick_typed').value"), before)
  expect_equal(k382Js("document.querySelectorAll('.sF-modal').length"), 0)
})

test_that("KIT-382 (b): without window.msrShell (a browser, an older shell) shinyFiles opens", {
  k382Driver$run_js("window.msrShell = undefined;")
  k382Driver$click(selector = "#pick")
  expect_true(k382Wait(function() k382Js("document.querySelectorAll('.sF-modal').length") > 0))
})
