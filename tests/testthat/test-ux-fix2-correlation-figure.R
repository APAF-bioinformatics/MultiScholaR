# Copy and the correlation filter's figure: the Copy takes the figure of the table in use, from the folder of the run
# that drew it, and removes none.

uxcName <- "12_correlation_filtered_combined_plots.png"

# The tab with the worker: normalise, apply the filter, then `after(press, fixture, paths)`.
uxcDrive <- function(after, type = "DIA", env = parent.frame()) {
  fixture <- if (type == "DIA_LIMPA") protNormW1LimpaOwner(env) else protNormCoreOwner(env)
  if (type %in% c("LFQ", "TMT")) fixture$manager$setWorkflowType(type)
  probe <- new.env()
  log <- new.env(parent = emptyenv())
  protNormW3Notices(log, fixture$root, env = env)
  protNormW3Managed(fixture, probe, env = env)
  click <- protNormW3Clicker()
  paths <- fixture$manager$.context$experiment_paths
  had <- exists("project_dirs", envir = .GlobalEnv, inherits = FALSE)
  previous <- if (had) get("project_dirs", envir = .GlobalEnv)
  withr::defer(if (had) assign("project_dirs", previous, envir = .GlobalEnv) else
    suppressWarnings(rm("project_dirs", envir = .GlobalEnv)), envir = env)
  protNormCoreQuiet(utils::capture.output(shiny::testServer(mod_prot_norm_server, args = list(
    workflow_data = fixture$workflow, experiment_paths = fixture$paths, omic_type = "proteomics",
    experiment_label = "core"), {
    press <- function(name, ...) {
      click(name, ...)(session)
      session$flushReact()
      for (i in seq_len(40L)) session$elapse(100)
    }
    do.call(session$setInputs, protNormW3Inputs("skip"))
    press("run_normalization")
    press("apply_correlation_filter")
    after(press, fixture, paths)
  })))
  invisible(NULL)
}

# The paths of the project as a later run of the application has them.
uxcReopened <- function(paths, run = "reopened") {
  paths$time_dir <- file.path(dirname(paths$time_dir), run)
  dir.create(paths$time_dir, showWarnings = FALSE, recursive = TRUE)
  paths
}

# "Copy to Publication Directory" as the Session Summary runs it; the figure it delivered (md5, or NA) and its notices.
uxcCopy <- function(workflow, paths, name = uxcName) {
  root <- dirname(paths$protein_qc_dir)
  full <- utils::modifyList(list(results_dir = root, results_summary_dir = file.path(root, "summary"),
    da_output_dir = file.path(root, "da"), pathway_dir = file.path(root, "pathway"), qc_dir = paths$protein_qc_dir,
    feature_qc_dir = paths$protein_qc_dir), paths)
  assign("project_dirs", list(proteomics_core = full), envir = .GlobalEnv)
  notes <- character()
  protNormCoreQuiet(utils::capture.output(result <- copyWorkflowSummaryResults(list(copy = list(required = character(), inherits = TRUE)), workflow,
    list(proteomics = full), "proteomics", "core", "d", FALSE, function(text, ...) notes <<- c(notes, text))))
  if (!is.null(result$error)) stop(result$error)
  figure <- file.path(full$results_summary_dir, "QC_figures", name)
  list(md5 = if (file.exists(figure)) unname(tools::md5sum(figure)) else NA_character_,
    notes = paste(notes, collapse = " | "))
}

uxcMd5 <- function(paths) unname(tools::md5sum(file.path(paths$time_dir, uxcName)))

# What a user does between the filter and the Copy.
uxcBetween <- list(
  "Run DA" = function(press, fixture) {
    manager <- fixture$manager
    withDIAStateScope(manager, function() commitDIADaArguments(manager,
      list(da_q_val_thresh = 0.05, treat_lfc_cutoff = 0, formula_string = "~ 0 + group"), new.env(),
      data.frame(contrasts = "B=groupB-groupA", full_format = "B=groupB-groupA"), "Protein.Ids"))
  },
  "a saved formula" = function(press, fixture) commitDIADesignFormula(fixture$manager, "~ 0 + group + batch"),
  "Save" = function(press, fixture) protNormCoreQuiet(fixture$workflow$export_session_for_copy()),
  "Undo then redo" = function(press, fixture) {
    manager <- fixture$manager
    plan <- qcUndoPlan(manager)
    withDIAStateScope(manager, function() selectWorkflowStateReference(manager, plan$back))
    press("run_normalization")
    press("apply_correlation_filter")
  })

for (type in c("DIA", "LFQ", "TMT")) for (step in names(uxcBetween)) local({
  type <- type
  step <- step
  test_that(paste(type, "the Copy holds the filter's figure after", step), {
    skip_if_not(workflowOwnerCapable())
    uxcDrive(type = type, after = function(press, fixture, paths) {
      before <- fixture$manager$getState()
      uxcBetween[[step]](press, fixture)
      expect_true(file.exists(file.path(paths$time_dir, uxcName)))
      drawn <- uxcMd5(paths)
      same <- uxcCopy(fixture$workflow, paths)
      expect_identical(same$md5, drawn, info = same$notes)
      for (run in c("reopened", "reopened-again")) {
        later <- uxcCopy(fixture$workflow, uxcReopened(paths, run))
        expect_identical(later$md5, drawn, info = paste(run, later$notes))
      }
      expect_identical(uxcMd5(paths), drawn)
    })
  })
})

# The project's own session file loaded into a new window: the owner and its state are read back from the file.
uxcLoaded <- function(archive, paths, envir = parent.frame()) {
  session <- new.env(parent = emptyenv())
  session$userData <- new.env(parent = emptyenv())
  session$onFlush <- session$onFlushed <- session$onSessionEnded <- function(...) function() invisible(NULL)
  workflow <- new.env(parent = emptyenv())
  workflow$state_manager <- WorkflowState$new(audit_enabled = FALSE)
  imported <- protNormCoreQuiet(openDIANativeSession(archive, paths$source_dir))
  protNormCoreQuiet(adoptDIANativeSession(imported, workflow, session, paths$source_dir, paths, replace = TRUE))
  withr::defer(closeDIAStateAdapter(workflow$state_manager), envir = envir)
  workflow
}

for (type in c("DIA", "LFQ", "TMT")) local({
  type <- type
  test_that(paste(type, "a session file loaded once and twice keeps the figure"), {
    skip_if_not(workflowOwnerCapable())
    uxcDrive(type = type, after = function(press, fixture, paths) {
      drawn <- uxcMd5(paths)
      uxcBetween[["Run DA"]](press, fixture)
      workflow <- fixture$workflow
      later <- paths
      for (run in c("window-2", "window-3")) {
        protNormCoreQuiet(if (identical(run, "window-2")) workflow$export_session_for_copy() else
          protSummaryRefreshArchive(workflow, later$source_dir, force = TRUE))
        archive <- jsonlite::read_json(file.path(later$source_dir, "filtered_session_latest.json"))$archive
        later <- uxcReopened(later, run)
        workflow <- uxcLoaded(file.path(later$source_dir, archive), later)
        copied <- uxcCopy(workflow, later)
        expect_identical(copied$md5, drawn, info = paste(run, copied$notes))
      }
      expect_identical(uxcMd5(paths), drawn)
    })
  })
})

test_that("the figure of an earlier normalisation is left out of the Copy and stays where it is", {
  skip_if_not(workflowOwnerCapable())
  uxcDrive(function(press, fixture, paths) {
    drawn <- uxcMd5(paths)
    press("run_normalization", norm_method = "median")
    # whatever the step left in this run's folder, the Copy takes none of it and removes none of it
    writeLines("earlier", file.path(paths$time_dir, uxcName))
    earlier <- uxcMd5(paths)
    expect_identical(uxcCopy(fixture$workflow, paths)$md5, NA_character_)
    expect_identical(uxcMd5(paths), earlier)
    later <- uxcReopened(paths)
    expect_identical(uxcCopy(fixture$workflow, later)$md5, NA_character_)
  })
})

test_that("a current table whose filter figure cannot be found is named as not copied", {
  skip_if_not(workflowOwnerCapable())
  uxcDrive(function(press, fixture, paths) {
    writeLines("another", file.path(paths$time_dir, uxcName))
    other <- uxcMd5(paths)
    result <- uxcCopy(fixture$workflow, paths)
    expect_identical(result$md5, NA_character_)
    expect_match(result$notes, "Correlation Filtered Plots")
    expect_identical(uxcMd5(paths), other)
    unlink(file.path(paths$time_dir, uxcName))
    expect_match(uxcCopy(fixture$workflow, uxcReopened(paths))$notes, "Correlation Filtered Plots")
  })
})

# A project of an earlier version has no note: the Copy says why and where the file is, and not to filter again.
test_that("without the figure's note the Copy says why and names the folder that holds a figure", {
  skip_if_not(workflowOwnerCapable())
  uxcDrive(function(press, fixture, paths) {
    unlink(file.path(paths$protein_qc_dir, ".correlation_figure.json"))
    later <- uxcReopened(paths)
    result <- uxcCopy(fixture$workflow, later)
    expect_identical(result$md5, NA_character_)
    expect_match(result$notes, paste0("The figure is in ", paths$time_dir, ". Check that it belongs to this analysis"),
      fixed = TRUE)
    expect_no_match(result$notes, "correlation filter again", fixed = TRUE)
    unlink(file.path(paths$time_dir, uxcName))
    result <- uxcCopy(fixture$workflow, later)
    expect_match(result$notes, "no record of which table the filter figure belongs to", fixed = TRUE)
    expect_no_match(result$notes, paths$time_dir, fixed = TRUE)
    expect_no_match(result$notes, "correlation filter again", fixed = TRUE)
  })
})

# DIA with limpa draws its filter figure under another name, which the Copy does not take: it is not named as missing.
test_that("DIA with limpa: the Copy does not report the other routes' figure as not copied", {
  skip_if_not(workflowOwnerCapable())
  uxcDrive(type = "DIA_LIMPA", after = function(press, fixture, paths) {
    expect_no_match(uxcCopy(fixture$workflow, paths)$notes, "Correlation Filtered Plots")
  })
})

test_that("a filter figure that cannot be found is named with what to do", {
  missing <- list(display_name = "Correlation Filtered Plots", error = "Source file not found: /a/figure.png")
  unwritten <- list(display_name = "Correlation Filtered Plots", error = "Failed to copy")
  advice <- paste("To include it, apply or skip the correlation filter again on the Normalisation tab, then run the",
    "differential analysis again.")
  expect_identical(omicSummaryNotCopiedText(list(missing)),
    paste("1 file could not be copied: Correlation Filtered Plots.", advice))
  expect_identical(omicSummaryNotCopiedText(list(unwritten)), "1 file could not be copied: Correlation Filtered Plots.")
})

test_that("DIA with limpa: the Copy holds the figure its filter drew, also in a reopened project", {
  skip_if_not(workflowOwnerCapable())
  uxcDrive(type = "DIA_LIMPA", after = function(press, fixture, paths) {
    figure <- file.path(paths$time_dir, "12_samplecorr_filtered_combined_plots.png")
    expect_true(file.exists(figure))
    drawn <- unname(tools::md5sum(figure))
    for (run in list(paths, uxcReopened(paths))) {
      copied <- uxcCopy(fixture$workflow, run, "12_samplecorr_filtered_combined_plots.png")
      expect_identical(copied$md5, drawn, info = copied$notes)
    }
  })
})

# The project's session file loaded into an empty project: `edit` changes the figure's note before the file is written.
uxcIntoEmpty <- function(type, edit = function(note) invisible(NULL), check) {
  name <- protCorrelationFigureName(type)
  uxcDrive(type = type, after = function(press, fixture, paths) {
    # as in the application, the figure is in a run's own folder under filtering_qc (the fixture draws it beside them)
    run <- file.path(paths$time_dir, "20260101_000000")
    dir.create(run)
    file.rename(file.path(paths$time_dir, name), file.path(run, name))
    note <- file.path(paths$protein_qc_dir, ".correlation_figure.json")
    noted <- jsonlite::read_json(note)
    noted$folder <- basename(run)
    jsonlite::write_json(noted, note, auto_unbox = TRUE)
    drawn <- unname(tools::md5sum(file.path(run, name)))
    edit(note)
    protNormCoreQuiet(fixture$workflow$export_session_for_copy())
    protNormCoreQuiet(protSummaryRefreshArchive(fixture$workflow, paths$source_dir, force = TRUE))
    archive <- jsonlite::read_json(file.path(paths$source_dir, "filtered_session_latest.json"))$archive
    root <- withr::local_tempdir()
    empty <- paths
    for (field in grep("_dir$", names(paths), value = TRUE)) {
      empty[[field]] <- file.path(root, field)
      dir.create(empty[[field]])
    }
    empty$publication_graphs_dir <- file.path(root, "publication_graphs")
    empty$time_dir <- file.path(empty$publication_graphs_dir, "filtering_qc", "new-window")
    dir.create(empty$time_dir, recursive = TRUE)
    workflow <- uxcLoaded(file.path(paths$source_dir, archive), empty)
    check(uxcCopy(workflow, empty, name), drawn)
  })
}

# DIA with limpa is covered in the browser: this fixture's limpa states cannot be exported.
for (type in c("DIA", "LFQ", "TMT")) local({
  type <- type
  test_that(paste(type, "a session loaded into an empty project keeps the filter's figure for the Copy"), {
    skip_if_not(workflowOwnerCapable())
    uxcIntoEmpty(type, check = function(copied, drawn) {
      expect_identical(copied$md5, drawn, info = copied$notes)
      expect_no_match(copied$notes, "Correlation Filtered Plots")
    })
  })
})

for (type in "DIA") local({
  type <- type
  test_that(paste(type, "a session without the figure's note loads, and the Copy claims no earlier version"), {
    skip_if_not(workflowOwnerCapable())
    uxcIntoEmpty(type, edit = unlink, check = function(copied, drawn) {
      expect_identical(copied$md5, NA_character_)
      expect_match(copied$notes, "no record of which table the filter figure belongs to", fixed = TRUE)
      expect_no_match(copied$notes, "earlier version", fixed = TRUE)
    })
  })
  test_that(paste(type, "a session whose note is of another table does not give the figure to the Copy"), {
    skip_if_not(workflowOwnerCapable())
    uxcIntoEmpty(type, edit = function(note) {
      noted <- jsonlite::read_json(note)
      noted$table <- "another-table"
      jsonlite::write_json(noted, note, auto_unbox = TRUE)
    }, check = function(copied, drawn) {
      expect_identical(copied$md5, NA_character_, info = copied$notes)
      expect_match(copied$notes, "Correlation Filtered Plots")
    })
  })
})
