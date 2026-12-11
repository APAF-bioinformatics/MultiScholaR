# KIT-353: a proteomics design saved by the design builder reopens in a fresh session as the type it was saved as.
# The saved folder is written by the builder's own writer (`persistProtDesignBuilderArtifacts`; only the cleaned table's
# stream out of the state owner is stood in for). The saved folder's config.ini records the type and wins over the
# session's configuration.

kit353Data <- function(type) {
  runs <- c("WT_1", "WT_2", "KO_1", "KO_2")
  data <- data.frame(Protein.Ids = rep(c("P1", "P2"), each = 4L), Run = rep(runs, 2L), stringsAsFactors = FALSE)
  if (type %in% c("DIA", "DIA_LIMPA")) {
    data$Precursor.Id <- paste0(data$Protein.Ids, "AAK2")
    data$Precursor.Charge <- 2L
    data$Stripped.Sequence <- paste0(data$Protein.Ids, "AAK")
    data$Precursor.Quantity <- c(10, 11, 20, 21, 30, 31, 40, 41)
  } else {
    data[[if (identical(type, "TMT")) "Abundance" else "Intensity"]] <- c(10, 11, 20, 21, 30, 31, 40, 41)
  }
  list(data = data, runs = runs)
}

# The folder the builder's save writes for a session of the given type (`type` NULL: a folder without a config.ini).
kit353SavedFolder <- function(type, env = parent.frame()) {
  testthat::local_mocked_bindings(
    writeDIADesignTable = function(manager, reference, path, ...) {
      utils::write.table(reference, file = path, sep = "\t", row.names = FALSE, quote = FALSE)
    },
    .env = env)
  folder <- tempfile("kit353-saved-")
  dir.create(folder)
  parts <- kit353Data(type %||% "LFQ")
  design <- data.frame(Run = parts$runs, group = rep(c("WT", "KO"), each = 2L), replicates = rep(1:2, 2L),
    stringsAsFactors = FALSE)
  workflow <- new.env(parent = emptyenv())
  workflow$state_manager <- WorkflowState$new(audit_enabled = FALSE)
  if (!is.null(type)) workflow$state_manager$setWorkflowType(type)
  workflow$config_list <- ini::read.ini(system.file("config", "config.ini", package = "MultiScholaR"))
  results <- list(design_matrix = design, data_reference = parts$data,
    contrasts_tbl = data.frame(contrasts = "groupKO-groupWT", stringsAsFactors = FALSE))
  suppressMessages(persistProtDesignBuilderArtifacts(results, workflow, folder))
  if (is.null(type)) unlink(file.path(folder, "config.ini"))
  folder
}

# A fresh session: a new project whose config.ini is the package default's (empty workflow type), or holds
# `sessionType`; a state owner of its own. Returns what the resume route reaches.
kit353Resume <- function(folder, sessionType = NULL, checkpoint = TRUE, env = parent.frame()) {
  source_dir <- tempfile("kit353-fresh-")
  dir.create(source_dir)
  file.copy(system.file("config", "config.ini", package = "MultiScholaR"), file.path(source_dir, "config.ini"))
  if (!is.null(sessionType)) {
    session <- ini::read.ini(file.path(source_dir, "config.ini"))
    session$globalParameters$workflow_type <- sessionType
    ini::write.ini(session, file.path(source_dir, "config.ini"))
  }
  workflow <- new.env(parent = emptyenv())
  workflow$state_manager <- WorkflowState$new(audit_enabled = FALSE)
  workflow$column_mapping <- NULL
  warned <- new.env(parent = emptyenv())
  warned$text <- character()
  testthat::local_mocked_bindings(
    log_warn = function(...) warned$text <- c(warned$text, paste(..., collapse = " ")),
    .package = "logger", .env = env)
  state <- NULL
  suppressMessages({
    artifacts <- loadProtDesignImportedConfigAndTables(workflow, list(source_dir = source_dir),
      file.path(folder, "design_matrix.tab"), file.path(folder, "data_cln.tab"),
      file.path(folder, "contrast_strings.tab"),
      readConfig = function(file) readConfigFile(file, create_workers = FALSE), showNotification = function(...) NULL)
    type <- initializeProtDesignImportedWorkflowState(workflow, artifacts$importedDesign, artifacts$importedDataCln,
      artifacts$importedContrasts, 9606L, "Homo sapiens")
    if (checkpoint) state <- buildProtDesignStateCheckpoint(workflow, type, "Import", validateColumnMapping = TRUE)
  })
  list(type = type, state = state, workflow = workflow, warned = warned$text)
}

test_that("KIT-353: an LFQ design saved by the builder reopens in a fresh session as LFQ", {
  resumed <- kit353Resume(kit353SavedFolder("LFQ"))
  expect_identical(resumed$type, "LFQ")
  expect_identical(resumed$workflow$state_manager$workflow_type, "LFQ")
  expect_identical(resumed$workflow$column_mapping$quantity_col, "Intensity")
  expect_identical(resumed$state, "protein_s4_initial")
})

test_that("KIT-353: a TMT design saved by the builder reopens as TMT", {
  resumed <- kit353Resume(kit353SavedFolder("TMT"))
  expect_identical(resumed$type, "TMT")
  expect_identical(resumed$workflow$column_mapping$quantity_col, "Abundance")
  expect_identical(resumed$state, "protein_s4_initial")
})

test_that("KIT-353: a DIA design saved by the builder reopens as DIA", {
  resumed <- kit353Resume(kit353SavedFolder("DIA"), checkpoint = FALSE)
  expect_identical(resumed$type, "DIA")
  expect_identical(resumed$workflow$column_mapping$quantity_col, "Precursor.Quantity")
})

test_that("KIT-353: a DIA_LIMPA design saved by the builder reopens as DIA_LIMPA, not as DIA", {
  resumed <- kit353Resume(kit353SavedFolder("DIA_LIMPA"), checkpoint = FALSE)
  expect_identical(resumed$type, "DIA_LIMPA")
  expect_identical(resumed$workflow$state_manager$workflow_type, "DIA_LIMPA")
  expect_identical(resumed$workflow$column_mapping$quantity_col, "Precursor.Quantity")
})

test_that("KIT-353: the saved folder's type wins over the session's, and the disagreement is warned with both types", {
  resumed <- kit353Resume(kit353SavedFolder("LFQ"), sessionType = "TMT")
  expect_identical(resumed$type, "LFQ")
  expect_identical(resumed$state, "protein_s4_initial")
  expect_true(any(grepl("workflow type TMT; the saved folder's is LFQ", resumed$warned, fixed = TRUE)))
  limpa <- kit353Resume(kit353SavedFolder("DIA_LIMPA"), sessionType = "DIA", checkpoint = FALSE)
  expect_identical(limpa$type, "DIA_LIMPA")
  expect_true(any(grepl("workflow type DIA; the saved folder's is DIA_LIMPA", limpa$warned, fixed = TRUE)))
})

test_that("KIT-353: a session type that agrees with the saved folder's gives no warning", {
  resumed <- kit353Resume(kit353SavedFolder("TMT"), sessionType = "TMT")
  expect_identical(resumed$type, "TMT")
  expect_false(any(grepl("the saved folder's is", resumed$warned, fixed = TRUE)))
})

test_that("KIT-353: a type the saved folder records that proteomics does not use is refused in plain words", {
  folder <- kit353SavedFolder("LFQ")
  config <- ini::read.ini(file.path(folder, "config.ini"))
  config$globalParameters$workflow_type <- "lipidomics_standard"
  ini::write.ini(config, file.path(folder, "config.ini"))
  expect_error(kit353Resume(folder, checkpoint = FALSE),
    "names the workflow type 'lipidomics_standard', which proteomics does not use", fixed = TRUE)
})

test_that("KIT-353: a saved config.ini that cannot be read is logged, not discarded", {
  logged <- character()
  testthat::local_mocked_bindings(
    log_warn = function(...) logged <<- c(logged, paste(..., collapse = " ")), .package = "logger")
  testthat::local_mocked_bindings(read.ini = function(...) stop("unreadable"), .package = "ini")
  expect_null(readProtDesignSavedWorkflowType("config.ini", fileExists = function(...) TRUE))
  expect_true(any(grepl("saved folder's config.ini could not be read: unreadable", logged, fixed = TRUE)))
})

test_that("KIT-353 (VAL-866): a saved folder that records no type is refused; the data is not guessed from, nor the session's type used", {
  folder <- kit353SavedFolder(NULL)
  expect_false(file.exists(file.path(folder, "config.ini")))
  expect_error(kit353Resume(folder, checkpoint = FALSE), class = "prot_design_no_recorded_workflow_type")
  expect_error(kit353Resume(folder, sessionType = "LFQ", checkpoint = FALSE), class = "prot_design_no_recorded_workflow_type")
  expect_error(kit353Resume(folder, checkpoint = FALSE),
    "does not record its workflow type (DIA, DIA-limpa, LFQ or TMT). Save the design again from the original import.",
    fixed = TRUE)
})

test_that("KIT-353 (VAL-866): a saved config.ini without the key is refused as a missing file is", {
  folder <- kit353SavedFolder("TMT")
  config <- ini::read.ini(file.path(folder, "config.ini"))
  config$globalParameters$workflow_type <- NULL
  ini::write.ini(config, file.path(folder, "config.ini"))
  expect_error(kit353Resume(folder, checkpoint = FALSE), class = "prot_design_no_recorded_workflow_type")
})

test_that("KIT-353 (VAL-866): the import step itself refuses a configuration without a type", {
  workflow <- new.env(parent = emptyenv())
  workflow$state_manager <- WorkflowState$new(audit_enabled = FALSE)
  workflow$config_list <- list()
  workflow$column_mapping <- NULL
  expect_error(
    suppressMessages(initializeProtDesignImportedWorkflowState(workflow, data.frame(Run = "S1"),
      data.frame(Protein.Ids = "P1", Run = "S1", Intensity = 1), NULL, 9606L, "Homo sapiens")),
    class = "prot_design_no_recorded_workflow_type")
})
