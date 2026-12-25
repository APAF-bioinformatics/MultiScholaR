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
    writeDIADesignTable = function(manager, reference, path, ...) writeLines("new data", path),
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
