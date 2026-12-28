# Round-two repairs of the desktop lane (UX audit G1-36, G6-08, G6-11, G6-15). The shell's own parts are tested by
# packaging/electron/messages.test.js and in the installed app.

test_that("G6-11: a folder that cannot lock is a problem, a disk without hard links is told apart, nothing is left", {
  folder <- withr::local_tempdir()
  expect_null(setupFolderProblem(folder))
  expect_true(setupFolderHasHardLinks(folder))
  expect_match(setupFolderProblem(folder, lockFn = function(path) FALSE), "cannot be locked")
  expect_false(setupFolderHasHardLinks(folder, linkFn = function(...) FALSE))
  expect_length(list.files(folder, all.files = TRUE, no.. = TRUE), 0L)
  other <- withr::local_tempdir()
  expect_true(setupLockWorks(file.path(other, "x.lock")))
  expect_false(setupLockWorks("x", runFn = function(...) list(status = 3L)))
  # No pipes to the probe's R process: R 4.6.1 on Windows can die asking whether a pipe is a terminal.
  given <- NULL
  setupLockWorks("x", runFn = function(...) {
    given <<- list(...)
    list(status = 0L)
  })
  expect_true(all(c("stdout", "stderr") %in% names(given)))
  expect_null(given$stdout)
  expect_null(given$stderr)
})

test_that("G6-11: a folder without file locks refuses a new and an existing project, a missing link only warns", {
  root <- withr::local_tempdir()
  base <- file.path(root, "old")
  dir.create(base)
  seen <- character()
  no_lock <- function(folder) { seen <<- c(seen, folder); "files in it cannot be locked" }
  new <- setupFolderVerdict(root, file.path(root, "new"), problemFn = no_lock, linksFn = function(folder) TRUE)
  expect_match(new$refusal, "cannot work in this folder")
  old <- setupFolderVerdict(root, base, problemFn = no_lock, linksFn = function(folder) TRUE)
  expect_match(old$refusal, "cannot open this project here")
  expect_match(old$refusal, "Copy the project to this computer's own disk and open it there")
  expect_identical(seen, c(root, base))
  unwritable <- setupFolderVerdict(root, base, problemFn = function(folder) "files cannot be written in it",
    linksFn = function(folder) TRUE)
  expect_null(unwritable$refusal)
  expect_match(unwritable$warnings, "may not work")
  exfat <- setupFolderVerdict(root, file.path(root, "new"), problemFn = function(folder) NULL,
    linksFn = function(folder) FALSE)
  expect_null(exfat$refusal)
  expect_match(exfat$warnings, "new DIA and DIA with limpa imports do not work")
  expect_match(exfat$warnings, "exported DIA session can be loaded and analysed here, but peptide quality control does not work")
  expect_match(exfat$warnings, "copy the project to this computer's own disk")
})

test_that("G6-11: only a DIA import is refused on a disk without hard links", {
  folder <- withr::local_tempdir()
  none <- function(folder) FALSE
  expect_true(protImportNeedsHardLinks("diann", "DIA", folder, linksFn = none))
  expect_true(protImportNeedsHardLinks("diann", "DIA_LIMPA", folder, linksFn = none))
  for (format in c("fragpipe", "maxquant", "pd_tmt", "spectronaut")) {
    expect_false(protImportNeedsHardLinks(format, "DIA", folder, linksFn = none))
  }
  expect_false(protImportNeedsHardLinks("diann", "DIA", folder, linksFn = function(folder) TRUE))
  expect_false(protImportNeedsHardLinks("diann", "DIA", NULL, linksFn = none))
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
  expect_match(desktopUnsavedWork(list(integration = bus), character()),
    "^Integration: press \"Save tables and figures to the project\" on its Results tab")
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

test_that("G6-08: the saved name keeps every alphabet and the plus sign, and carries the assay", {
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
  frame <- generateProtDAVolcanoPlotGlimma(list(), selected_contrast = "α+β_vs_Ω=a-b",
    fdr_column = "fdr_qvalue")
  evaluate <- desktopTestPage(paste0("<!doctype html><html><body><div id=\"proteomics_workflow-differential_expression-v\">",
    as.character(htmltools::tagAppendAttributes(frame, `data-assay` = "LC+MS neg")), "</div></body></html>"))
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
  expect_identical(names, sprintf("proteomics_%s_LC+MS_neg_α+β_vs_Ω_%s.%s",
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
  registerChooserTypedPath(shiny::reactiveValues(), session, "fasta_typed", "file", c("fasta", "FA"),
    current = shiny::reactiveVal(), accept = function(path) NULL)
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

test_that("G1-36: a saved or opened peptide checkpoint counts as exported, and the sentence names its button", {
  manager <- list(workflow_type = "DIA", current_state = "qvalue_filtered", states = list(qvalue_filtered =
    list(timestamp = 1)), getHistory = function() list("raw_data_s4", "qvalue_filtered"))
  bus <- shiny::reactiveValues(state_manager = manager, tab_status = list(setup_import = "complete",
    design_matrix = "complete", normalization = "pending"), processing_log = list())
  expect_identical(desktopKeepSentence("proteomics", bus),
    "Proteomics: press \"Save peptide checkpoint\" to keep the peptide data.")
  local_mocked_bindings(saveDIAPeptideCheckpoint = function(...) list(archive_path = "a.msdia.tar"))
  shiny::testServer(function(input, output, session) {
    protPeptideCheckpointServer(input, output, session,
      list(workflow_data = bus, experiment_paths = NULL, qc_trigger = shiny::reactiveVal(FALSE)))
  }, {
    session$setInputs(save_peptide_checkpoint = 1)
    expect_length(desktopUnsavedWork(list(proteomics = bus), session$userData$exported_work), 0L)
    later <- manager
    later$current_state <- "precursor_rollup"
    later$states$precursor_rollup <- list(timestamp = 2)
    bus$state_manager <- later
    expect_length(desktopUnsavedWork(list(proteomics = bus), session$userData$exported_work), 1L)
  })
})

test_that("G1-36: a new import and a changed design are asked about again", {
  manager <- WorkflowState$new()
  manager$saveState("normalised", 1, list(), "normalised")
  bus <- list(state_manager = manager, design_matrix = data.frame(run = "a", group = "x"),
    tab_status = list(setup_import = "complete", normalization = "complete"))
  session <- list(userData = new.env())
  markSessionExported(bus, session = session)
  expect_length(desktopUnsavedWork(list(lipidomics = bus), session$userData$exported_work), 0L)
  redesigned <- bus
  redesigned$design_matrix$group <- "y"
  expect_length(desktopUnsavedWork(list(lipidomics = redesigned), session$userData$exported_work), 1L)
  reimported <- bus
  reimported$import_stamp <- "import-2"
  expect_length(desktopUnsavedWork(list(lipidomics = reimported), session$userData$exported_work), 1L)
})

test_that("G1-36: comparisons saved after an export are work that was not exported", {
  manager <- WorkflowState$new()
  manager$saveState("normalised", 1, list(), "normalised")
  bus <- list(state_manager = manager, tab_status = list(setup_import = "complete", normalization = "complete"),
    contrasts_tbl = data.frame(contrasts = "B-A"))
  session <- list(userData = new.env())
  markSessionExported(bus, session)
  expect_length(desktopUnsavedWork(list(lipidomics = bus), session$userData$exported_work), 0L)
  bus$contrasts_tbl <- data.frame(contrasts = c("B-A", "C-A"))
  expect_length(desktopUnsavedWork(list(lipidomics = bus), session$userData$exported_work), 1L)
})

test_that("G1-36: a second proteomics import is stamped, so it does not count as exported", {
  bus <- new.env()
  bus$processing_log <- list(setup_import = list(n_proteins = 1))
  import <- function() {
    completeProtImportSuccessState(bus, list(), list(data = data.frame(a = 1), import_summary = list()), "diann",
      complete = function(notify) list(), removeModal = function() NULL, showNotification = function(...) NULL,
      messageFn = function(...) NULL)
    bus$import_stamp
  }
  first <- import()
  expect_type(first, "character")
  expect_false(identical(first, import()))
})

test_that("G6-11: the hard-link warning is taken away on an import that needs no hard links, and not on a DIA one", {
  removed <- character()
  local_mocked_bindings(removeNotification = function(id, ...) removed <<- c(removed, id), .package = "shiny")
  session <- list(sendNotification = function(...) NULL)
  clearProtHardLinkWarning("diann", "DIA", session)
  expect_length(removed, 0L)
  clearProtHardLinkWarning("fragpipe", "DIA", session)
  expect_identical(removed, "setup_folder_links")
  expect_match(PROT_IMPORT_NO_HARD_LINKS_TEXT, "Close MultiScholaR, start it again")
})

test_that("G1-36: an import is stamped on the omic's bus", {
  bus <- shiny::reactiveValues(state_manager = NULL, processing_log = list())
  local_mocked_bindings(bindWorkflowOmicsOwnerAtImport = function(...) NULL, setWorkflowOmicsBusTables = function(...) NULL)
  config <- list(shell = list(routes = list("LIPIDOMICS"), bus = list(data_type = "lipid"), label = "Lipidomics"),
    import = list(validation_noun = "Features"))
  stamps <- shiny::isolate({
    commitOmicImportFeatureTable(bus, list(assays = list(), processing_log = list(a = 1)), config, function(...) NULL)
    first <- bus$import_stamp
    commitOmicImportFeatureTable(bus, list(assays = list(), processing_log = list(a = 1)), config, function(...) NULL)
    c(first, bus$import_stamp)
  })
  expect_identical(anyDuplicated(stamps), 0L)
  expect_length(stamps, 2L)
})

test_that("G1-36: a differential analysis leaves an exported proteomics table exported", {
  manager <- structure(list(current_state = "correlation_filtered", history = list("correlation_filtered")),
    class = "DIAStateAdapter")
  manager$getHistory <- function() manager$history
  reference <- "one"
  local_mocked_bindings(getWorkflowStateReference = function(...) list(entity_id = reference),
    readComponentMetadata = function(...) list(data = list(components = list(protein = list(entity_id = "table-1")))))
  bus <- list(state_manager = manager, tab_status = list(setup_import = "complete", normalization = "complete"))
  session <- list(userData = new.env())
  markSessionExported(bus, session = session)
  reference <- "two"
  manager$history <- list("correlation_filtered", "correlation_filtered")
  bus$state_manager <- manager
  expect_length(desktopUnsavedWork(list(proteomics = bus), session$userData$exported_work), 0L)
})

test_that("G6-11: Continue with Integration alone refuses a new and an existing project without file locks", {
  local_mocked_bindings(setupLockWorks = function(...) FALSE, setup_shiny_logger = function() invisible(NULL),
    setupOnWindows = function() FALSE)
  local_mocked_bindings(log_info = function(...) invisible(NULL), log_warn = function(...) invisible(NULL),
    log_error = function(...) invisible(NULL), .package = "logger")
  base <- withr::local_tempdir()
  dir.create(file.path(base, "old"))
  withr::with_options(list(multischolar.test_mode = TRUE), shiny::testServer(app_server, {
    session$setInputs(selected_omics = "integration")
    session$setInputs(start_analysis = 1)
    session$setInputs(experiment_label = "new", project_dir = base)
    session$setInputs(confirm_setup = 1)
    expect_match(folder_problem(), "cannot work in this folder: files in it cannot be locked")
    expect_null(values$project_base_dir)
    session$setInputs(experiment_label = "old")
    session$setInputs(confirm_setup = 2)
    expect_match(folder_problem(), "cannot open this project here")
    expect_null(values$project_base_dir)
  }))
})

test_that("G1-36: the page is told whether a differential analysis was run; Integration does not count", {
  none <- list(tab_status = list(setup_import = "complete"))
  expect_false(desktopAnalysisRun(list()))
  expect_false(desktopAnalysisRun(list(lipidomics = none, integration = list())))
  expect_false(desktopAnalysisRun(list(integration = list(tab_status = list(differential_analysis = "complete")))))
  expect_true(desktopAnalysisRun(list(lipidomics = list(tab_status = list(differential_analysis = "complete")))))
  expect_true(desktopAnalysisRun(list(proteomics = list(tab_status = list(differential_expression = "complete")))))
})
