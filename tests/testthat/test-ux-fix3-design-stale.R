library(testthat)

# An import whose design and data are the ones held takes over its comparisons and formula. The Design page is told of
# them, also for a folder with the design file alone, and also when the project's design files cannot be written.

for (file in c("test-ux-fix2-design-folder.R", "test-kit368-builder-adopts-import.R")) {
  for (expr in parse(test_path(file))) if (is.call(expr) && identical(expr[[1L]], as.name("<-"))) eval(expr)
}

.uxs3_ready <- function(omic, env = parent.frame()) {
  project <- .uxds_project(omic, env)
  if (is.null(project$session$ns)) project$session$ns <- function(id) id
  if (is.null(project$session$userData)) project$session$userData <- new.env(parent = emptyenv())
  testthat::local_mocked_bindings(registerOmicsDesignResaveConfirmation = function(...) invisible(NULL), .env = env)
  manager <- project$workflow$state_manager
  state <- project$config$design$state_name
  # a step after the design, as after Quality Control
  .uxs3_in(project, withWorkflowStateScope(manager, function() manager$saveState("later_step",
    manager$getState(state), shiny::isolate(project$workflow$config_list), "later")))
  project$reversed <- sub("^(group[^-]+)-(group.+)$", "\\2-\\1", project$contrast)
  project
}

.uxs3_in <- function(project, expr) shiny::withReactiveDomain(project$session, suppressMessages(expr))

.uxs3_folder <- function(project, contrast, formula = NULL, only = FALSE, env = parent.frame()) {
  folder <- withr::local_tempdir(.local_envir = env)
  files <- list.files(project$folder, full.names = TRUE)
  if (only) files <- files[basename(files) %in% c("design_matrix.tab", "config.ini", "manifest.json")]
  file.copy(files, folder)
  writeLines(contrast, file.path(folder, "contrast_strings.tab"))
  if (!is.null(formula)) writeLines(c("[deAnalysisParameters]", paste("formula_string =", formula)),
    file.path(folder, "config.ini"))
  folder
}

# The import, with its question answered; what the page was told.
.uxs3_import <- function(project, folder) {
  signal <- shiny::reactiveVal(NULL)
  .uxs3_in(project, runOmicsDesignImport(project$workflow, project$paths, folder, NULL, project$config,
    project$session, designImported = signal))
  pending <- project$session$userData[[omicsDesignResaveKey(project$session)]]
  if (is.function(pending)) .uxs3_in(project, pending())
  shiny::isolate(signal())
}

.uxs3_bus <- function(project) shiny::isolate(project$workflow$contrasts_tbl)$contrasts
.uxs3_file <- function(project) readLines(file.path(project$folder, "contrast_strings.tab"))

for (omic in c("lipidomics", "metabolomics", "transcriptomics")) local({
  omic <- omic

  test_that(sprintf("an import of a design-file-only folder tells the page of its comparisons (%s)", omic), {
    skip_if_not(workflowOwnerCapable())
    seen <- .uxds_events()
    project <- .uxs3_ready(omic)
    told <- .uxs3_import(project, .uxs3_folder(project, project$reversed, only = TRUE))
    expect_identical(.uxs3_bus(project), project$reversed)
    expect_false(is.null(told), info = paste(seen$events, collapse = " | "))
    expect_identical(told$contrasts_tbl$contrasts, project$reversed)
    expect_true(told$kept$comparisons)
  })

  if (!identical(omic, "transcriptomics")) {
    test_that(sprintf("an import of a design-file-only folder tells the page of its formula (%s)", omic), {
      skip_if_not(workflowOwnerCapable())
      .uxds_events()
      project <- .uxs3_ready(omic)
      # first the comparisons as a folder gives them, so that the second import differs in the formula alone
      .uxs3_import(project, .uxs3_folder(project, project$contrast, only = TRUE))
      told <- .uxs3_import(project,
        .uxs3_folder(project, project$contrast, formula = "~ 0 + group + replicates", only = TRUE))
      expect_false(is.null(told))
      expect_identical(gsub(" ", "", told$kept$formula), "~0+group+replicates")
      expect_false(told$kept$comparisons)
    })
  }

  for (only in c(FALSE, TRUE)) local({
    only <- only
    kind <- if (only) "design-file-only" else "full"
    test_that(sprintf("files that cannot be written: the page is told, the message is true, Save writes them (%s, %s)",
        omic, kind), {
      skip_if_not(workflowOwnerCapable())
      seen <- .uxds_events()
      project <- .uxs3_ready(omic)
      folder <- .uxs3_folder(project, project$reversed, only = only)
      held <- function(...) stop("the file is open in another program")
      told <- local({
        testthat::local_mocked_bindings(replaceOmicsDesignSet = held, writeOmicsDesignArtifacts = held,
          updateOmicsOwnDesignFolder = held)
        seen$events <- character()
        .uxs3_import(project, folder)
      })
      expect_identical(.uxs3_bus(project), project$reversed)
      expect_identical(.uxs3_file(project), project$contrast)
      expect_false(is.null(told))
      said <- paste(seen$events, collapse = " | ")
      expect_match(said, paste("The imported comparisons are in use. Run the differential analysis again for them.",
        "The design files in the project folder could not be updated and were left as they were.",
        "Close any program that has the files open, then press Save Design."), fixed = TRUE)
      expect_no_match(said, "Comparisons saved", fixed = TRUE)
      expect_no_match(said, "Import the folder again", fixed = TRUE)
      # Save Design with nothing changed on the page, the files closed
      workflow <- project$workflow
      results <- shiny::isolate(buildOmicsDesignSavePayload(workflow$design_matrix, character(0),
        getWorkflowOmicsBusTables(workflow, "data_cln"),
        workflow$column_mapping, NULL, workflow$config_list, "~ 0 + group",
        idKey = project$config$design$id_mapping_key, unmarkedWithoutColumn = FALSE))
      results$contrasts_tbl <- shiny::isolate(workflow$contrasts_tbl)
      if (identical(omic, "transcriptomics")) {
        results$group_levels <- project$config$design$group_levels(results$design_matrix, character())
      }
      .uxs3_in(project, runOmicsDesignCommit(results, workflow, project$paths, NULL, project$config, project$session))
      expect_identical(.uxs3_file(project), project$reversed)
    })
  })
})
