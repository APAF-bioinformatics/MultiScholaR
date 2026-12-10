# KIT-353: a proteomics design saved by the design builder reopens in a fresh session as the type it was saved as.
# The fresh session's configuration has no workflow type; the saved folder's config.ini records it.

kit353SavedFolder <- function(type, quantity) {
  folder <- tempfile("kit353-saved-")
  dir.create(folder)
  runs <- c("WT_1", "WT_2", "KO_1", "KO_2")
  design <- data.frame(Run = runs, group = rep(c("WT", "KO"), each = 2L), replicates = rep(1:2, 2L),
    stringsAsFactors = FALSE)
  data <- data.frame(Protein.Ids = rep(c("P1", "P2"), each = 4L), Run = rep(runs, 2L),
    stringsAsFactors = FALSE)
  data[[quantity]] <- c(10, 11, 20, 21, 30, 31, 40, 41)
  utils::write.table(design, file.path(folder, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE)
  utils::write.table(data, file.path(folder, "data_cln.tab"), sep = "\t", row.names = FALSE, quote = FALSE)
  writeLines("groupKO-groupWT", file.path(folder, "contrast_strings.tab"))
  # As the builder's save writes it.
  if (!is.null(type)) {
    ini::write.ini(list(globalParameters = list(workflow_type = type, number_of_cpus = "1")),
      file.path(folder, "config.ini"))
  }
  folder
}

# A fresh session: a new project whose config.ini holds the default's empty workflow type; a state owner of its own.
kit353Resume <- function(folder) {
  source_dir <- tempfile("kit353-fresh-")
  dir.create(source_dir)
  file.copy(system.file("config", "config.ini", package = "MultiScholaR"), file.path(source_dir, "config.ini"))
  workflow <- new.env(parent = emptyenv())
  workflow$state_manager <- WorkflowState$new(audit_enabled = FALSE)
  workflow$column_mapping <- NULL
  suppressMessages(suppressWarnings({
    artifacts <- loadProtDesignImportedConfigAndTables(workflow, list(source_dir = source_dir),
      file.path(folder, "design_matrix.tab"), file.path(folder, "data_cln.tab"),
      file.path(folder, "contrast_strings.tab"),
      readConfig = function(file) readConfigFile(file, create_workers = FALSE), showNotification = function(...) NULL)
    type <- initializeProtDesignImportedWorkflowState(workflow, artifacts$importedDesign, artifacts$importedDataCln,
      artifacts$importedContrasts, 9606L, "Homo sapiens")
    state <- buildProtDesignStateCheckpoint(workflow, type, "Import", validateColumnMapping = TRUE)
  }))
  list(type = type, state = state, workflow = workflow)
}

test_that("KIT-353: an LFQ design saved by the builder reopens in a fresh session as LFQ", {
  resumed <- kit353Resume(kit353SavedFolder("LFQ", "Intensity"))
  expect_identical(resumed$type, "LFQ")
  expect_identical(resumed$workflow$state_manager$workflow_type, "LFQ")
  expect_identical(resumed$workflow$column_mapping$quantity_col, "Intensity")
  expect_identical(resumed$state, "protein_s4_initial")
})

test_that("KIT-353: a TMT design saved by the builder reopens as TMT", {
  resumed <- kit353Resume(kit353SavedFolder("TMT", "Abundance"))
  expect_identical(resumed$type, "TMT")
  expect_identical(resumed$workflow$column_mapping$quantity_col, "Abundance")
  expect_identical(resumed$state, "protein_s4_initial")
})

test_that("KIT-353: a saved folder that records no type is read as before (protein-level data is TMT)", {
  resumed <- kit353Resume(kit353SavedFolder(NULL, "Abundance"))
  expect_identical(resumed$type, "TMT")
})
