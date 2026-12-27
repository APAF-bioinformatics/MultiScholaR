library(testthat)

# A date or time column of a design is a label: it is read as text, as the file writes it, so the session can store the
# design. A Save that fails before the session holds the design leaves the files and the workflow as they were.

uxFailDated <- function() {
  data.frame(Run = c("s1", "s2"), group = c("WT", "KO"), replicates = c(1, 1), visit = c("2026-03-01", "2026-03-15"),
    taken = c("2026-03-01 10:30", "2026-03-15 09:00"), clock = c("10:30:00", "09:00:00"), stringsAsFactors = FALSE)
}

test_that("date and time columns of a saved design folder are read as the text in the file", {
  path <- withr::local_tempfile(fileext = ".tab")
  utils::write.table(uxFailDated(), path, sep = "\t", row.names = FALSE, quote = FALSE)
  read <- eval(formals(loadProtDesignImportedConfigAndTables)$readTabular,
    environment(loadProtDesignImportedConfigAndTables))
  for (table in list(read(path), readOmicsDesignTable(path, labels = TRUE), readOmicsDesignTable(path, labels = FALSE))) {
    for (column in c("visit", "taken", "clock")) {
      expect_identical(as.character(table[[column]]), uxFailDated()[[column]])
      expect_type(table[[column]], "character")
    }
  }
})

# The earlier design, on disk and on the workflow.
uxFailEarlier <- function(workflow, dir) {
  writeLines(c("Run\tgroup", "old\tOLD"), file.path(dir, "design_matrix.tab"))
  writeLines("earlier data", file.path(dir, "data_cln.tab"))
  writeLines("groupOLD-groupNEW", file.path(dir, "contrast_strings.tab"))
  writeLines("{}", file.path(dir, "manifest.json"))
  workflow$design_matrix <- data.frame(Run = "old", group = "OLD")
  workflow$contrasts_tbl <- data.frame(contrasts = "groupOLD-groupNEW")
}
uxFailState <- function(workflow, dir) {
  files <- sort(list.files(dir))
  list(files = stats::setNames(lapply(file.path(dir, files), readLines), files),
    bus = lapply(c("design_matrix", "data_cln", "contrasts_tbl", "config_list", "column_mapping", "design_renames",
      "ruv_control_list"), function(field) workflow[[field]]))
}

for (omic in c("lipidomics", "metabolomics")) local({
  omic <- omic
  test_that(sprintf("a save that cannot be stored leaves the earlier design on disk and in the session (%s)", omic), {
    kind <- if (identical(omic, "lipidomics")) "lipid" else "metab"
    helper <- function(what) get(sprintf("module_ci_%s_design_%s", kind, what))
    payload <- helper("payload")(layout = "combined")
    workflow <- helper("workflow")(payload)
    dir <- withr::local_tempdir()
    uxFailEarlier(workflow, dir)
    before <- uxFailState(workflow, dir)
    config <- validateOmicGuiConfig(omicGuiConfig(omic))
    config$design$build_object <- function(...) stop("the store refuses")
    expect_error(suppressWarnings(suppressMessages(shiny::withReactiveDomain(omicsOwnerSession(),
      commitOmicsDesign(workflow, payload, dir, config)))), class = "omics_design_save_failed")
    expect_identical(uxFailState(workflow, dir), before)
  })
})

test_that("a proteomics save that cannot be stored leaves the earlier design on disk and in the session", {
  dir <- withr::local_tempdir()
  workflow <- new.env(parent = emptyenv())
  workflow$state_manager <- list(workflow_type = "LFQ")
  workflow$column_mapping <- list(run_col = "Run", protein_col = "Protein.Ids")
  workflow$config_list <- list(deAnalysisParameters = list(formula_string = "~ 0 + group"))
  uxFailEarlier(workflow, dir)
  before <- uxFailState(workflow, dir)
  testthat::local_mocked_bindings(
    # as the real writer, which puts a new file in the earlier one's place
    writeDIADesignTable = function(manager, reference, path, ...) {
      unlink(path)
      writeLines("new data", path)
    },
    buildProtDesignStateCheckpoint = function(...) stop("the store refuses"),
    setDIAOwnedPayload = function(workflowData, name, value) {
      workflowData[[name]] <- value
      workflowData
    },
    protDesignSaveRefusal = function(...) NULL)
  results <- list(design_matrix = data.frame(Run = c("s1", "s2"), group = c("WT", "KO"), replicates = 1),
    data_cln = data.frame(Run = c("s1", "s2")), contrasts_tbl = data.frame(contrasts = "groupKO-groupWT"),
    config_list = list(deAnalysisParameters = list(formula_string = "~ 0 + group")))
  saved <- suppressWarnings(suppressMessages(shiny::withReactiveDomain(shiny::MockShinySession$new(),
    runProtDesignBuilderObserverShell(results, workflow, list(source_dir = dir), NULL,
      showProcessingModal = function() NULL, saveRefusal = function(...) NULL))))
  expect_identical(uxFailState(workflow, dir), before)
})

test_that("the put-back after a failed proteomics save keeps the record that the files are behind the session", {
  dir <- withr::local_tempdir()
  workflow <- new.env(parent = emptyenv())
  context <- new.env()
  context$design_files_behind <- TRUE
  workflow$state_manager <- list(workflow_type = "LFQ", .context = context)
  workflow$column_mapping <- list(run_col = "Run", protein_col = "Protein.Ids")
  workflow$config_list <- list(deAnalysisParameters = list(formula_string = "~ 0 + group"))
  uxFailEarlier(workflow, dir)
  before <- uxFailState(workflow, dir)
  testthat::local_mocked_bindings(
    # as the real writer, which puts a new file in the earlier one's place
    writeDIADesignTable = function(manager, reference, path, ...) {
      unlink(path)
      writeLines("new data", path)
    },
    buildProtDesignStateCheckpoint = function(...) stop("the store refuses"),
    setDIAOwnedPayload = function(workflowData, name, value) {
      workflowData[[name]] <- value
      workflowData
    },
    protDesignSaveRefusal = function(...) NULL,
    noteProtDesignFilesBehind = function(workflowData, behind) context$noted <- c(context$noted, behind))
  results <- list(design_matrix = data.frame(Run = c("s1", "s2"), group = c("WT", "KO"), replicates = 1),
    data_cln = data.frame(Run = c("s1", "s2")), contrasts_tbl = data.frame(contrasts = "groupKO-groupWT"),
    config_list = list(deAnalysisParameters = list(formula_string = "~ 0 + group")))
  saved <- suppressWarnings(suppressMessages(shiny::withReactiveDomain(shiny::MockShinySession$new(),
    runProtDesignBuilderObserverShell(results, workflow, list(source_dir = dir), NULL,
      showProcessingModal = function() NULL, saveRefusal = function(...) NULL))))
  expect_identical(uxFailState(workflow, dir), before)
  expect_true(utils::tail(context$noted, 1L))
})

for (omic in c("lipidomics", "metabolomics")) local({
  omic <- omic
  test_that(sprintf("earlier files that cannot be put back are said not to match the design in use (%s)", omic), {
    kind <- if (identical(omic, "lipidomics")) "lipid" else "metab"
    helper <- function(what) get(sprintf("module_ci_%s_design_%s", kind, what))
    payload <- helper("payload")(layout = "combined")
    workflow <- helper("workflow")(payload)
    dir <- withr::local_tempdir()
    uxFailEarlier(workflow, dir)
    earlier <- readLines(file.path(dir, "design_matrix.tab"))
    config <- validateOmicGuiConfig(omicGuiConfig(omic))
    # something else takes the design file's place, so that the earlier one cannot be moved back
    config$design$build_object <- function(...) {
      unlink(file.path(dir, "design_matrix.tab"))
      dir.create(file.path(dir, "design_matrix.tab", "held"), recursive = TRUE)
      stop("the store refuses")
    }
    error <- tryCatch(suppressWarnings(suppressMessages(shiny::withReactiveDomain(omicsOwnerSession(),
      commitOmicsDesign(workflow, payload, dir, config)))), omics_design_save_failed = function(e) e)
    expect_s3_class(error, "omics_design_save_failed")
    expect_identical(readLines(file.path(dir, error$files_not_restored, "design_matrix.tab")), earlier)
    said <- character()
    testthat::local_mocked_bindings(showOmicsDesignRefusal = function(text, ...) said <<- c(said, text),
      logOmicsDesignSaveError = function(...) NULL)
    shiny::withReactiveDomain(shiny::MockShinySession$new(), omicsDesignSaveFailed(error$message, error))
    expect_identical(said, omicsDesignFilesMismatchText(error$files_not_restored))
    expect_false(grepl("still in use", said, fixed = TRUE))
  })

  test_that(sprintf("a failure after the design is stored says the design was saved (%s)", omic), {
    said <- character()
    testthat::local_mocked_bindings(commitOmicsDesign = function(...) list(object = NULL),
      rememberOmicsDesignCommit = function(...) stop("a later step fails"),
      showOmicsDesignRefusal = function(text, ...) said <<- c(said, text), logOmicsDesignSaveError = function(...) NULL)
    shiny::withReactiveDomain(shiny::MockShinySession$new(), runOmicsDesignCommitNow(list(), new.env(),
      list(source_dir = tempdir()), NULL, validateOmicGuiConfig(omicGuiConfig(omic))))
    expect_identical(said, omicsDesignAfterSaveFailureText())
  })
})

test_that("a data table is set aside without a copy, and files that cannot be set aside refuse the save", {
  testthat::skip_on_os("windows")
  dir <- withr::local_tempdir()
  writeLines("earlier data", file.path(dir, "data_cln.tab"))
  workflow <- new.env(parent = emptyenv())
  kept <- keepOmicsDesignSave(workflow, dir)
  copy <- list.files(dir, pattern = "^data_cln[.]tab$", recursive = TRUE, full.names = TRUE)
  expect_length(copy, 2L)
  # the same file under two names: what is written into one is read from the other
  cat("one more line\n", file = copy[[1L]], append = TRUE)
  expect_identical(readLines(copy[[1L]]), readLines(copy[[2L]]))
  expect_true(kept$restore())
  kept$drop()
  expect_identical(list.files(dir), "data_cln.tab")
  Sys.chmod(dir, "0500")
  withr::defer(Sys.chmod(dir, "0700"))
  expect_error(keepOmicsDesignSave(workflow, dir), "read-only", class = "omics_design_refused")
})
