# Copy of a reopened project: the figure of the correlation filter sits in the folder of the run that drew it.

uxcName <- "12_correlation_filtered_combined_plots.png"

# The tab with the worker: normalise, apply the filter, then `after(press, fixture, paths)`.
uxcDrive <- function(after, env = parent.frame()) {
  fixture <- protNormCoreOwner(env)
  probe <- new.env()
  log <- new.env(parent = emptyenv())
  protNormW3Notices(log, fixture$root, env = env)
  protNormW3Managed(fixture, probe, env = env)
  click <- protNormW3Clicker()
  paths <- fixture$manager$.context$experiment_paths
  had <- exists("project_dirs", envir = .GlobalEnv, inherits = FALSE)
  previous <- if (had) get("project_dirs", envir = .GlobalEnv)
  assign("project_dirs", list(proteomics_core = paths), envir = .GlobalEnv)
  withr::defer(if (had) assign("project_dirs", previous, envir = .GlobalEnv) else rm("project_dirs", envir = .GlobalEnv),
    envir = env)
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
uxcReopened <- function(paths) {
  paths$time_dir <- file.path(dirname(paths$time_dir), "reopened")
  dir.create(paths$time_dir, showWarnings = FALSE, recursive = TRUE)
  paths
}

test_that("a reopened project's Copy finds the correlation filter's figure of the current table", {
  skip_if_not(workflowOwnerCapable())
  uxcDrive(function(press, fixture, paths) {
    drawn <- file.path(paths$time_dir, uxcName)
    expect_true(file.exists(drawn))
    later <- uxcReopened(paths)
    restoreProtCorrelationFigure(fixture$manager, later)
    expect_true(file.exists(file.path(later$time_dir, uxcName)))
    expect_identical(unname(tools::md5sum(file.path(later$time_dir, uxcName))), unname(tools::md5sum(drawn)))
  })
})

test_that("the figure of an earlier normalisation is never copied", {
  skip_if_not(workflowOwnerCapable())
  uxcDrive(function(press, fixture, paths) {
    expect_true(file.exists(file.path(paths$time_dir, uxcName)))
    press("run_normalization", norm_method = "median")
    # the earlier run's figure leaves this run's folder before the Copy, and a reopened project is given none
    restoreProtCorrelationFigure(fixture$manager, paths)
    expect_false(file.exists(file.path(paths$time_dir, uxcName)))
    later <- uxcReopened(paths)
    restoreProtCorrelationFigure(fixture$manager, later)
    expect_false(file.exists(file.path(later$time_dir, uxcName)))
  })
})
