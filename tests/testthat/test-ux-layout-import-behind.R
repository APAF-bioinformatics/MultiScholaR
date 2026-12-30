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
  sayProtSessionDesignBehind(workflow, list(design_files_behind = TRUE), tempdir())
  expect_true(context$design_files_behind)
  expect_match(paste(seen$events, collapse = " "), "exported while the project's design files were not updated",
    fixed = TRUE)
  held <- TRUE
  sayProtSessionDesignBehind(workflow, list(design_files_behind = TRUE), tempdir())
  expect_false(context$design_files_behind)
  sayProtSessionDesignBehind(workflow, list(), tempdir())
  expect_false(context$design_files_behind)
})

test_that("the report press asks once the record is in place, before the render", {
  text <- paste(deparse(body(renderWorkflowSummaryReport)), collapse = " ")
  at <- function(name) as.integer(regexpr(name, text, fixed = TRUE))
  expect_gt(at("assertWorkflowDesignFilesNotRead"), at("workflowSummaryReportSettings"))
  expect_lt(at("assertWorkflowDesignFilesNotRead"), at("workflowSummaryRenderReport"))
})
