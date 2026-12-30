library(testthat)

# A changed-design folder import whose write of the project's design files fails: the notice stays, the step is not
# complete, a report that would read the files is refused, a session export says so, the record does not name the earlier file; Save clears it.

for (file in c("test-ux-fix2-design-folder.R", "test-kit368-builder-adopts-import.R", "test-ux-fix3-design-stale.R",
    "test-ux-layout-stale-join.R")) {
  for (expr in parse(test_path(file))) if (is.call(expr) && identical(expr[[1L]], as.name("<-"))) eval(expr)
}

.uxib_text <- "The design is loaded, but this project's design files were not updated: "
.uxib_again <- "Press Save on the Design page to try again."

# The folder of a changed design: the first run moved to a group of its own name.
.uxib_changed <- function(project, env = parent.frame()) {
  folder <- .uxs3_folder(project, project$contrast, env = env)
  path <- file.path(folder, "design_matrix.tab")
  design <- utils::read.delim(path, colClasses = "character", check.names = FALSE)
  design$batch <- rep(c("a", "b"), length.out = nrow(design))
  utils::write.table(design, path, sep = "\t", row.names = FALSE, quote = FALSE)
  folder
}

# The project folder is locked for the import, so that the real writer fails.
.uxib_locked <- function(project, folder) {
  Sys.chmod(project$folder, "500")
  on.exit(Sys.chmod(project$folder, "700"))
  .uxs3_import(project, folder)
}

.uxib_status <- function(project) shiny::isolate(project$workflow$tab_status)$design_matrix
.uxib_design_file <- function(project) file.path(project$folder, "design_matrix.tab")
.uxib_recorded <- function(project) {
  shiny::isolate(project$workflow$state_manager)$.context$snapshot$file_dependencies$design_file$sha256
}

for (omic in c("lipidomics", "metabolomics", "transcriptomics")) local({
  omic <- omic

  test_that(sprintf("a failed write of a changed folder import is said, kept and leaves the step open (%s)", omic), {
    skip_if_not(workflowOwnerCapable())
    skip_if(Sys.info()[["user"]] == "root", "root writes into a locked folder")
    seen <- .uxds_events()
    project <- .uxs3_ready(omic)
    notice <- .uxj_notice(project)
    folder <- .uxib_changed(project)
    earlier <- hashWorkflowFile(.uxib_design_file(project))
    seen$events <- character()
    .uxib_locked(project, folder)
    said <- paste(seen$events, collapse = " | ")
    expect_match(said, .uxib_text, fixed = TRUE)
    expect_match(said, .uxib_again, fixed = TRUE)
    expect_no_match(said, "Design imported successfully", fixed = TRUE)
    expect_match(notice$text, .uxib_text, fixed = TRUE)
    expect_identical(.uxib_status(project), "pending")
    expect_false(identical(.uxib_recorded(project), earlier))
    expect_identical(.uxib_recorded(project), hashWorkflowFile(file.path(folder, "design_matrix.tab")))
    manager <- shiny::isolate(project$workflow$state_manager)
    expect_true(omicsDesignFilesAreBehind(manager))

    .uxj_save(project)
    expect_null(notice$text)
    expect_false(omicsDesignFilesAreBehind(manager))
    expect_identical(.uxib_status(project), "complete")
    expect_true("batch" %in% names(utils::read.delim(.uxib_design_file(project), check.names = FALSE)))
  })

  test_that(sprintf("a written folder import records the project's new design file (%s)", omic), {
    skip_if_not(workflowOwnerCapable())
    seen <- .uxds_events()
    project <- .uxs3_ready(omic)
    notice <- .uxj_notice(project)
    notice$text <- "left from before"
    seen$events <- character()
    .uxs3_import(project, .uxib_changed(project))
    expect_match(paste(seen$events, collapse = " | "), "Design imported successfully", fixed = TRUE)
    expect_null(notice$text)
    expect_identical(.uxib_status(project), "complete")
    if (!identical(omic, "lipidomics")) {
      expect_identical(.uxib_recorded(project), hashWorkflowFile(.uxib_design_file(project)))
    }
  })

  test_that(sprintf("a failed write of an import that takes over comparisons leaves the step open (%s)", omic), {
    skip_if_not(workflowOwnerCapable())
    skip_if(Sys.info()[["user"]] == "root", "root writes into a locked folder")
    seen <- .uxds_events()
    project <- .uxs3_ready(omic)
    notice <- .uxj_notice(project)
    folder <- .uxs3_folder(project, project$reversed)
    seen$events <- character()
    .uxib_locked(project, folder)
    said <- paste(seen$events, collapse = " | ")
    expect_match(said, "The imported comparisons are in use.", fixed = TRUE)
    expect_match(said, .uxib_text, fixed = TRUE)
    expect_no_match(said, "Comparisons saved", fixed = TRUE)
    expect_identical(.uxib_status(project), "pending")
    .uxj_save(project)
    expect_null(notice$text)
    expect_identical(.uxib_status(project), "complete")
    expect_identical(.uxs3_file(project), project$reversed)
  })
})

test_that("while the design files are behind, only a report that would read them is refused", {
  context <- new.env()
  context$design_files_behind <- TRUE
  workflow <- list(state_manager = structure(list(.context = context), class = "DIAStateAdapter"))
  paths <- list(source_dir = withr::local_tempdir())
  record <- function(design = TRUE, comparisons = TRUE) {
    jsonlite::write_json(c(if (design) list(design = list(rows = list(list(Run = "a")))),
      list(analyses = list(differential_abundance = if (comparisons) list(contrasts = list(list(contrasts = "b-a")))))),
      file.path(paths$source_dir, "analysis_record.json"), auto_unbox = TRUE)
  }
  refused <- function(omic = "lipidomics") {
    inherits(tryCatch(assertWorkflowDesignFilesNotRead(workflow, paths, omic),
      workflow_design_files_behind = function(e) e), "workflow_design_files_behind")
  }
  expect_true(refused())
  expect_error(assertWorkflowDesignFilesNotRead(workflow, paths, "proteomics"), "Press Save on the Design page")
  expect_false(refused("transcriptomics"))
  record()
  expect_false(refused())
  record(design = FALSE)
  expect_true(refused())
  record(comparisons = FALSE)
  expect_true(refused())
  context$design_files_behind <- FALSE
  expect_false(refused())
})

# Proteomics: a saved folder imported into a new project, then another folder whose write fails.
.uxib_prot <- function(env = parent.frame()) {
  saved <- .uxdf_folder("LFQ", env)
  source_dir <- withr::local_tempdir(.local_envir = env)
  file.copy(system.file("config", "config.ini", package = "MultiScholaR"), file.path(source_dir, "config.ini"))
  session <- shiny::MockShinySession$new()
  workflow <- shiny::reactiveValues()
  project <- list(saved = saved, session = session, workflow = workflow, folder = source_dir,
    paths = list(source_dir = source_dir, results_dir = withr::local_tempdir(.local_envir = env)))
  .uxs3_in(project, shiny::isolate(workflow$state_manager <- createDIASessionOwner(workflow, project$paths, session)))
  .uxib_prot_import(project, saved$folder)
  project
}

.uxib_prot_import <- function(project, folder) {
  workflow <- project$workflow
  .uxs3_in(project, shiny::isolate({
    artifacts <- loadProtDesignImportedConfigAndTables(workflow, project$paths, file.path(folder, "design_matrix.tab"),
      file.path(folder, "data_cln.tab"), file.path(folder, "contrast_strings.tab"),
      readConfig = function(file) readConfigFile(file, create_workers = FALSE), showNotification = function(...) NULL)
    runProtDesignImportConfirmationFlow(workflow, project$paths, list(importPath = folder,
      designFile = file.path(folder, "design_matrix.tab"), fastaPath = NULL), artifacts, 9606L, "Homo sapiens",
      project$session, hydrateFastaSidecar = function(...) NULL, hydrateUniprotSidecar = function(...) NULL,
      completePostCheckpointFn = function(workflowData, successMessage, successNotificationId, ...) {
        finishProtDesignPostCheckpoint(workflowData, NULL, successMessage, successNotificationId)
      })
  }))
}

.uxib_prot_save <- function(project) {
  workflow <- project$workflow
  results <- shiny::isolate(list(design_matrix = workflow$design_matrix, data_reference = workflow$data_cln,
    contrasts_tbl = workflow$contrasts_tbl, config_list = workflow$config_list))
  .uxs3_in(project, shiny::isolate(runProtDesignBuilderObserverShell(results, workflow, project$paths, project$session,
    NULL)))
}

test_that("proteomics: a failed write of a changed folder import is said, kept and Save clears it", {
  skip_if_not(workflowOwnerCapable())
  skip_if(Sys.info()[["user"]] == "root", "root writes into a locked folder")
  seen <- .uxds_events()
  project <- .uxib_prot()
  notice <- .uxj_notice(project)
  folder <- .uxib_changed(list(folder = project$saved$folder, contrast = "groupKO-groupWT"))
  earlier <- hashWorkflowFile(.uxib_design_file(project))
  seen$events <- character()
  Sys.chmod(project$folder, "500")
  withr::defer(Sys.chmod(project$folder, "700"))
  .uxib_prot_import(project, folder)
  Sys.chmod(project$folder, "700")
  said <- paste(seen$events, collapse = " | ")
  expect_match(said, .uxib_text, fixed = TRUE)
  expect_no_match(said, "Design imported successfully", fixed = TRUE)
  expect_match(notice$text, .uxib_text, fixed = TRUE)
  expect_identical(.uxib_status(project), "pending")
  expect_false(identical(.uxib_recorded(project), earlier))
  expect_true(omicsDesignFilesAreBehind(shiny::isolate(project$workflow$state_manager)))

  .uxib_prot_save(project)
  expect_null(notice$text)
  expect_false(omicsDesignFilesAreBehind(shiny::isolate(project$workflow$state_manager)))
  expect_identical(.uxib_status(project), "complete")
  expect_true("batch" %in% names(utils::read.delim(.uxib_design_file(project), check.names = FALSE)))
})

test_that("proteomics: a failed write of an import that takes over comparisons leaves the step open", {
  skip_if_not(workflowOwnerCapable())
  skip_if(Sys.info()[["user"]] == "root", "root writes into a locked folder")
  seen <- .uxds_events()
  testthat::local_mocked_bindings(registerOmicsDesignResaveConfirmation = function(...) invisible(NULL))
  project <- .uxib_prot()
  notice <- .uxj_notice(project)
  manager <- shiny::isolate(project$workflow$state_manager)
  .uxs3_in(project, shiny::isolate(withWorkflowStateScope(manager, function() manager$saveState("later_step",
    manager$getState(protDesignStateName(manager)), project$workflow$config_list, "later"))))
  folder <- .uxs3_folder(list(folder = project$saved$folder), "groupWT-groupKO")
  seen$events <- character()
  Sys.chmod(project$folder, "500")
  withr::defer(Sys.chmod(project$folder, "700"))
  .uxib_prot_import(project, folder)
  Sys.chmod(project$folder, "700")
  said <- paste(seen$events, collapse = " | ")
  expect_match(said, "The imported comparisons are in use.", fixed = TRUE)
  expect_match(said, .uxib_text, fixed = TRUE)
  expect_no_match(said, "Comparisons saved", fixed = TRUE)
  expect_identical(.uxib_status(project), "pending")
  .uxib_prot_save(project)
  expect_null(notice$text)
  expect_identical(.uxib_status(project), "complete")
  expect_identical(.uxs3_file(project), "groupWT-groupKO")
})

test_that("a session export made while the design files are behind records it, and a load says so", {
  context <- new.env()
  context$design_files_behind <- TRUE
  manager <- structure(list(.context = context), class = "DIAStateAdapter")
  captured <- NULL
  testthat::local_mocked_bindings(
    isDIANativeSession = function(...) TRUE, withDIAStateScope = function(manager, f) f(),
    collectDIANativeSessionMetadata = function(...) list(metadata = list(), references = list()),
    ensureTrxSessionProject = function(...) "project", collectDIANativeGuiFiles = function(...) list(),
    diaProjectInputFingerprint = function(...) list(),
    runDIANativeSessionExport = function(manager, metadata, ...) {
      captured <<- metadata
      list(publication = list(archive_path = "a.msdia.tar", latest_path = "latest"))
    })
  export <- function() runProtNormExportSessionWorkflow(list(state_manager = manager), NULL, NULL, tempdir(),
    withProgressFn = function(message, value, expr) expr, incProgressFn = function(...) NULL)
  export()
  expect_true(captured$design_files_behind)
  context$design_files_behind <- FALSE
  export()
  expect_null(captured$design_files_behind)

  seen <- .uxds_events()
  held <- FALSE
  testthat::local_mocked_bindings(omicsDesignFilesHold = function(...) held)
  workflow <- list(state_manager = manager)
  sayOmicsSessionDesignBehind(workflow, list(design_files_behind = TRUE), tempdir())
  expect_true(context$design_files_behind)
  expect_match(paste(seen$events, collapse = " "), "exported while the project's design files were not updated",
    fixed = TRUE)
  held <- TRUE
  sayOmicsSessionDesignBehind(workflow, list(design_files_behind = TRUE), tempdir())
  expect_false(context$design_files_behind)
  sayOmicsSessionDesignBehind(workflow, list(), tempdir())
  expect_false(context$design_files_behind)
})

test_that("the report press asks once the record is in place, before the render", {
  text <- paste(deparse(body(renderWorkflowSummaryReport)), collapse = " ")
  at <- function(name) as.integer(regexpr(name, text, fixed = TRUE))
  expect_gt(at("assertWorkflowDesignFilesNotRead"), at("workflowSummaryReportSettings"))
  expect_lt(at("assertWorkflowDesignFilesNotRead"), at("workflowSummaryRenderReport"))
})

# The wide omics' session files: exported while the project's design file is the earlier one, then loaded.
local({
  for (file in c("test-workflow-omics-sessions.R", "test-ux-fix2-omics-session.R", "test-ux-fix2-session-h2.R")) {
    for (e in parse(testthat::test_path(file))) {
      if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, parent.frame(2L))
    }
  }
})

.uxib_said <- "exported while the project's design files were not updated"

.uxib_earlier_file <- function(design, source_dir) {
  design <- as.data.frame(design)
  design$group <- rev(as.character(design$group))
  utils::write.table(design, file.path(source_dir, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE)
}

for (omic in c("lipidomics", "metabolomics")) local({
  case <- omicsSessionCase(omic)
  test_that(sprintf("a %s session exported while the design files are behind says so when loaded", case$omic), {
    skip_if_not(workflowOwnerCapable())
    for (behind in c(TRUE, FALSE)) {
      root <- withr::local_tempdir()
      paths <- h2Project(case, file.path(root, "a"))
      workflow <- omicsSessionWorkflow(case, paths$source_dir, omicsOwnerSession())
      .uxib_earlier_file(workflow$design_matrix, paths$source_dir)
      workflow$state_manager$.context$design_files_behind <- behind
      omicsSessionExport(case, workflow, paths$source_dir)
      archive <- list.files(paths$source_dir, "[.]msdia[.]tar$", full.names = TRUE)[[1L]]
      rds <- list.files(paths$source_dir, "_latest[.]rds$", full.names = TRUE)[[1L]]
      expect_identical(isTRUE(readRDS(rds)$design_files_behind), behind)
      loaded <- h2Load(case, h2Project(case, file.path(root, "b")), chosen = archive)
      expect_identical(loaded$result$status, "success", info = loaded$notes)
      expect_identical(grepl(.uxib_said, loaded$notes, fixed = TRUE), behind, info = loaded$notes)
      expect_identical(omicsDesignFilesAreBehind(loaded$workflow$state_manager), behind)
      # the .rds load writes the design files from the file: nothing is behind then
      from_rds <- h2Load(case, h2Project(case, file.path(root, "c")), chosen = rds)
      expect_identical(from_rds$result$status, "success", info = from_rds$notes)
      expect_false(grepl(.uxib_said, from_rds$notes, fixed = TRUE))
      expect_false(omicsDesignFilesAreBehind(from_rds$workflow$state_manager))
    }
  })
})

test_that("a transcriptomics session exported while the design files are behind says so when loaded", {
  helpers <- new.env(parent = globalenv())
  for (e in parse(testthat::test_path("test-ux-fix-trx-session.R"))) {
    if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, helpers)
  }
  helpers$trxSessionSkip()
  root <- withr::local_tempdir()
  corpus <- file.path(root, "corpus")
  dir.create(corpus)
  design <- helpers$trxSessionCorpus(corpus)
  exported <- helpers$trxSessionNormalised(file.path(root, "made"), corpus, design, FALSE)
  .uxib_earlier_file(exported$workflow$design_matrix, exported$paths$source_dir)
  exported$workflow$state_manager$.context$design_files_behind <- TRUE
  helpers$trxSessionExport(exported)
  archive <- list.files(exported$paths$source_dir, "[.]msdia[.]tar$", full.names = TRUE)[[1L]]
  empty <- helpers$trxSessionEmptyProject(file.path(root, "empty"))
  notes <- character()
  testthat::local_mocked_bindings(showNotification = function(ui, ...) notes <<- c(notes, paste(ui, collapse = " ")),
    .package = "shiny")
  loaded <- shiny::isolate(loadTrxDaSession(empty$session, empty$workflow, new.env(), empty$paths, chosen = archive))
  expect_identical(loaded$status, "success", info = loaded$message)
  expect_true(any(grepl(.uxib_said, notes, fixed = TRUE)))
  expect_true(omicsDesignFilesAreBehind(shiny::isolate(empty$workflow$state_manager)))
})

# Proteomics: the export button's workflow writes the session file, the load button opens it.
test_that("a proteomics session exported while the design files are behind says so when loaded, and not otherwise", {
  helpers <- new.env(parent = environment())
  for (e in parse(testthat::test_path("test-ux-fix-export-audit.R"), keep.source = FALSE)) {
    if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, helpers)
    if (is.call(e) && identical(e[[1L]], as.name("for"))) eval(e, helpers)
  }
  helpers$uxfShiny()
  said <- character()
  testthat::local_mocked_bindings(showNotification = function(ui, ...) said <<- c(said, paste(ui, collapse = " ")),
    withProgress = function(message = NULL, value = NULL, expr, ...) force(expr), incProgress = function(...) NULL,
    updateTextAreaInput = function(...) NULL, showModal = function(...) NULL, removeNotification = function(...) NULL,
    .package = "shiny")
  for (behind in c(TRUE, FALSE)) {
    fixture <- helpers$uxfOwner()
    norm <- new.env(parent = emptyenv())
    helpers$uxaNormaliseWith(fixture, norm, "quantile")
    source_dir <- fixture$paths$source_dir
    .uxib_earlier_file(fixture$workflow$design_matrix, source_dir)
    # the comparisons file agrees with the window: only the design differs
    writeLines(as.character(fixture$workflow$contrasts_tbl$contrasts), file.path(source_dir, "contrast_strings.tab"))
    fixture$manager$.context$design_files_behind <- behind
    helpers$uxaExport(fixture, norm)
    expect_length(list.files(source_dir, "[.]msdia[.]tar$"), 1L)
    workflow <- shiny::reactiveValues(state_manager = WorkflowState$new(audit_enabled = FALSE))
    da_data <- shiny::reactiveValues()
    said <- character()
    shiny::testServer(function(input, output, session) {
      da_server_load_session_handler(input, output, session, da_data, workflow, list(source_dir = source_dir))
    }, {
      session$setInputs(load_filtered_session = 1)
      session$flushReact()
    })
    expect_match(paste(said, collapse = " | "), "loaded", ignore.case = TRUE)
    expect_identical(any(grepl(.uxib_said, said, fixed = TRUE)), behind, info = paste(said, collapse = " | "))
    manager <- shiny::isolate(workflow$state_manager)
    expect_identical(omicsDesignFilesAreBehind(manager), behind)
  }
})
