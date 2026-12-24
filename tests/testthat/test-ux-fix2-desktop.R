# Round-two repairs of the desktop lane (UX audit G1-36, G6-08, G6-11, G6-15). The shell's own parts are tested by
# packaging/electron/messages.test.js and in the installed app.

test_that("G6-11: a folder whose disk refuses hard links or file locks is refused, and nothing is left behind", {
  folder <- withr::local_tempdir()
  expect_null(setupFolderProblem(folder))
  expect_match(setupFolderProblem(folder, linkFn = function(...) FALSE), "hard links")
  expect_match(setupFolderProblem(folder, lockFn = function(...) stop("Filelock error (997)")), "cannot be locked")
  expect_match(setupFolderProblem(folder, lockFn = function(...) NULL), "cannot be locked")
  expect_length(list.files(folder, all.files = TRUE, no.. = TRUE), 0L)
})

test_that("G1-36: finished work is unexported until it is marked, and again after a further step", {
  manager <- WorkflowState$new()
  bus <- list(state_manager = manager, tab_status = list(setup_import = "pending", normalization = "pending"))
  session <- list(userData = new.env())
  expect_length(desktopUnsavedWork(list(proteomics = bus), character()), 0L)
  bus$tab_status$setup_import <- "complete"
  expect_match(desktopUnsavedWork(list(proteomics = bus), character()), "Export Filtered Data Session.*after normalisation")
  manager$saveState("normalised", 1, list(), "normalised")
  bus$tab_status$normalization <- "complete"
  lipid <- bus
  expect_identical(desktopUnsavedWork(list(lipidomics = lipid), character()),
    "Lipidomics: press \"Export Normalized Data\" on the Normalization tab.")
  markSessionExported(bus, session = session)
  expect_length(desktopUnsavedWork(list(proteomics = bus), session$userData$exported_work), 0L)
  Sys.sleep(0.01)
  manager$saveState("normalised", 2, list(), "normalised again")
  expect_length(desktopUnsavedWork(list(proteomics = bus), session$userData$exported_work), 1L)
})

test_that("G1-36: an integration counts while its trained model has no saved results", {
  model <- list(reference = list(entity_id = "model-1"))
  bus <- list(state_manager = WorkflowState$new(), integration_model = NULL, tab_status = list())
  expect_length(desktopUnsavedWork(list(integration = bus), character()), 0L)
  bus$integration_model <- model
  expect_match(desktopUnsavedWork(list(integration = bus), character()), "^Integration: ")
  bus$integration_results <- list(model = "model-1")
  expect_length(desktopUnsavedWork(list(integration = bus), character()), 0L)
})

# The first built-app run of this lane: reading the export button's label after every flush kept R busy for a minute
# before a pressed button was looked at.
test_that("G1-36: telling the window after each flush builds each omic's configuration once", {
  built <- 0L
  local_mocked_bindings(omicGuiConfig = function(omic_type) {
    built <<- built + 1L
    list(norm = list(panels = list(export = list(label = "Export Filtered Data Session"))))
  })
  flush <- NULL
  sent <- list()
  session <- list(userData = new.env(), onFlushed = function(callback, once) flush <<- callback,
    sendCustomMessage = function(type, message) sent[[length(sent) + 1L]] <<- message)
  bus <- list(state_manager = WorkflowState$new(), tab_status = list(setup_import = "complete"))
  registerDesktopState(session, list(workflow_state = list(proteomics = bus)))
  for (i in 1:20) flush()
  expect_identical(built, 1L)
  expect_length(sent, 1L)
  expect_match(sent[[1L]]$unsaved[[1L]], "Export Filtered Data Session")
})

# G6-15: Glimma's "Save Plot" entries are `<a href="#">`. In the volcano's frame a press also loaded the application.
test_that("G6-15: pressing a Glimma save entry keeps the volcano's page in its frame", {
  skip_if_not_installed("chromote")
  skip_if_not_installed("Glimma")
  save_tools <- paste(readLines(system.file("htmlwidgets/lib/GlimmaV2/saveTools.js", package = "Glimma")), collapse = "\n")
  page <- paste0("<html><body><div id=\"controls\">volcano</div><script>", save_tools, "\n",
    "var view = { toImageURL: function() { window.saved = true; return Promise.resolve('data:text/plain,x'); } };",
    "addSavePlotButton(document.getElementById('controls'), view);</script></body></html>")
  local_mocked_bindings(isDIAResultManifest = function(...) TRUE, resolveDIAInteractiveVolcanoAsset = function(...) page,
    daResultsSignificanceMethod = function(...) "storey")
  frame <- generateProtDAVolcanoPlotGlimma(list(), selected_contrast = "A.vs.B", fdr_column = "fdr_qvalue")
  parent <- withr::local_tempfile(fileext = ".html")
  writeLines(paste0("<!doctype html><html><body>", as.character(frame), "</body></html>"), parent)

  browser <- chromote::ChromoteSession$new()
  withr::defer(browser$close())
  browser$Page$navigate(paste0("file://", parent))
  evaluate <- function(script) browser$Runtime$evaluate(script, returnByValue = TRUE)$result$value
  Sys.sleep(2)
  inside <- "document.querySelector('iframe').contentWindow"
  expect_identical(evaluate(paste0(inside, ".location.href")), "about:srcdoc")
  evaluate(paste0("Array.from(", inside, ".document.querySelectorAll('a')).find(a => /PNG/.test(a.innerText)).click()"))
  Sys.sleep(2)
  expect_identical(evaluate(paste0(inside, ".location.href")), "about:srcdoc")
  expect_true(evaluate(paste0(inside, ".saved === true")))
})

# Loads a page in a real browser and returns a function that evaluates script in it.
desktopTestPage <- function(html, envir = parent.frame()) {
  file <- withr::local_tempfile(fileext = ".html", .local_envir = envir)
  writeLines(html, file)
  browser <- chromote::ChromoteSession$new()
  withr::defer(browser$close(), envir = envir)
  browser$Page$navigate(paste0("file://", file))
  Sys.sleep(2)
  function(script) browser$Runtime$evaluate(script, returnByValue = TRUE)$result$value
}

test_that("G6-08: a figure and a table saved from the interactive volcano are named after what they show", {
  skip_if_not_installed("chromote")
  skip_if_not_installed("Glimma")
  save_tools <- paste(readLines(system.file("htmlwidgets/lib/GlimmaV2/saveTools.js", package = "Glimma")), collapse = "\n")
  page <- paste0("<html><head><script>window.names = []; function saveAs(blob, name) { window.names.push(name); }",
    "</script></head><body><div id=\"controls\">volcano</div><script>", save_tools, "\n",
    "var view = { toImageURL: function() { return Promise.resolve('data:text/plain,x'); } };",
    "HTMLAnchorElement.prototype.dispatchEvent = function() { window.names.push(this.getAttribute('download')); };",
    "addSavePlotButton(document.getElementById('controls'), view, view);</script></body></html>")
  local_mocked_bindings(isDIAResultManifest = function(...) TRUE, resolveDIAInteractiveVolcanoAsset = function(...) page,
    daResultsSignificanceMethod = function(...) "storey")
  frame <- generateProtDAVolcanoPlotGlimma(list(), selected_contrast = "groupB_vs_groupA=groupB-groupA",
    fdr_column = "fdr_qvalue")
  evaluate <- desktopTestPage(paste0("<!doctype html><html><body><div id=\"proteomics_workflow-differential_expression-v\">",
    as.character(frame), "</div></body></html>"))
  inside <- "document.querySelector('iframe').contentWindow"
  press <- function(label) {
    evaluate(paste0("Array.from(", inside, ".document.querySelectorAll('a')).find(a => a.innerText === '", label,
      "').click()"))
    Sys.sleep(1)
  }
  press("Summary plot (PNG)")
  press("Expression plot (SVG)")
  evaluate(paste0(inside, ".saveJSONArrayToCSV([{ a: 1 }])"))
  names <- unlist(evaluate(paste0(inside, ".names")))
  expect_identical(names, sprintf("proteomics_%s_groupB_vs_groupA_%s.%s",
    c("volcano_plot", "expression_plot", "volcano_table"), format(Sys.Date()), c("png", "svg", "csv")))
})

test_that("G6-08: a table's CSV button names the file after the table, and the window keeps its title", {
  skip_if_not_installed("chromote")
  evaluate <- desktopTestPage(paste0("<html><head><title>MultiScholaR</title></head><body>",
    "<div class=\"html-widget\" id=\"proteomics_workflow-quality_control-design_table\">",
    "<button class=\"buttons-csv\" onclick=\"window.seen = document.title\"><span>CSV</span></button></div>",
    "<script>", desktopShellScript(), "</script></body></html>"))
  evaluate("document.querySelector('span').click()")
  expect_identical(evaluate("window.seen"), paste0("proteomics_quality_control_design_table_", format(Sys.Date())))
  Sys.sleep(4)
  expect_identical(evaluate("document.title"), "MultiScholaR")
})

test_that("G6-09: a path box tells the page its file types, and the file window's request carries them", {
  sent <- list()
  session <- list(ns = function(id) paste0("m-", id), sendCustomMessage = function(type, message) sent[[type]] <<- message)
  shiny::testServer(function(input, output, session_) {
    registerChooserTypedPath(input, session, "fasta_typed", "file", c("fasta", "FA"), current = shiny::reactiveVal(),
      accept = function(path) NULL)
  }, NULL)
  expect_identical(sent[["msr-chooser-types"]], list(box = "m-fasta_typed", types = I(c("fasta", "fa"))))

  skip_if_not_installed("chromote")
  evaluate <- desktopTestPage(paste0("<html><body><input id=\"m-fasta_typed\">",
    "<button class=\"shinyFiles\" id=\"m-fasta_file\">Select File</button><script>",
    "var handlers = {}; window.Shiny = { addCustomMessageHandler: function(n, f) { handlers[n] = f; },",
    " setInputValue: function() {} };",
    "window.msrShell = { choosePath: function(r) { window.request = r; return Promise.resolve(null); } };",
    chooserShellScript(), "</script></body></html>"))
  evaluate("handlers['msr-chooser-types']({ box: 'm-fasta_typed', types: ['fasta', 'fa'] }); document.querySelector('button').click()")
  Sys.sleep(1)
  expect_identical(unlist(evaluate("window.request")), c(kind = "file", types1 = "fasta", types2 = "fa"))
})
