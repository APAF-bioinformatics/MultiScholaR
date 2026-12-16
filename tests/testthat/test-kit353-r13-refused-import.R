# KIT-353 audit R1-3: a refused proteomics "Import Existing Design" leaves the session as it found it: the workflow type
# on the state owner, the design matrix, the cleaned data, the configuration and the column mapping. Function level; the
# import frame's steps are injected as in test-kit247-import-config.R, the type-setting step is the real one.

kit353R13Session <- function() {
  workflow <- new.env(parent = emptyenv())
  workflow$state_manager <- WorkflowState$new(audit_enabled = FALSE)
  workflow$state_manager$setWorkflowType("TMT")
  workflow$config_list <- list(globalParameters = list(workflow_type = "TMT"))
  workflow$design_matrix <- data.frame(Run = "T1", group = "A")
  workflow$data_cln <- data.frame(Protein.Ids = "P0", Run = "T1", Abundance = 1)
  workflow$contrasts_tbl <- data.frame(contrasts = "groupB-groupA")
  workflow$column_mapping <- list(protein_col = "Protein.Ids", run_col = "Run", quantity_col = "Abundance")
  # the window's own organism, which the import (taxon 9606 below) overwrites before the type check can refuse
  workflow$taxon_id <- 562L
  workflow$organism_name <- "Escherichia coli"
  workflow
}

kit353R13Import <- function(workflow, flow) {
  runProtDesignImportObserverShell(workflowData = workflow, experimentPaths = list(), importPath = "unused",
    taxonId = 9606L, organismName = "Homo sapiens", session = NULL,
    resolveImportArtifacts = function(importPath, selectedFastaPath) list(ok = TRUE, designFile = "d",
      dataClnFile = "c", contrastFile = "k"),
    loadImportedArtifacts = function(workflowData, experimentPaths, designFile, dataClnFile, contrastFile) {
      # what the loader does: the saved folder's configuration, with its recorded type, replaces the session's
      workflowData$config_list <- list(globalParameters = list(workflow_type = "LFQ"))
      list(importedDesign = data.frame(Run = "L1", group = "B"),
        importedDataCln = data.frame(Protein.Ids = "P1", Run = "L1", Intensity = 2),
        importedContrasts = data.frame(contrasts = "groupA-groupB"))
    },
    runImportConfirmationFlow = flow,
    showNotification = function(...) invisible(NULL), removeNotification = function(...) invisible(NULL))
}

test_that("KIT-353 R1-3: a refused import after the type is set puts back the type, the data and the configuration", {
  workflow <- kit353R13Session()
  before <- as.list(workflow)
  result <- suppressMessages(kit353R13Import(workflow, function(workflowData, importedArtifacts, taxonId,
      organismName, ...) {
    initializeProtDesignImportedWorkflowState(workflowData, importedArtifacts$importedDesign,
      importedArtifacts$importedDataCln, importedArtifacts$importedContrasts, taxonId, organismName)
    stop("Missing required columns in data_cln: Abundance")
  }))
  expect_false(result$ok)
  expect_match(result$errorMessage, "Missing required columns in data_cln: Abundance", fixed = TRUE)
  expect_identical(workflow$state_manager$workflow_type, "TMT")
  expect_identical(workflow$config_list, before$config_list)
  expect_identical(workflow$design_matrix, before$design_matrix)
  expect_identical(workflow$data_cln, before$data_cln)
  expect_identical(workflow$contrasts_tbl, before$contrasts_tbl)
  expect_identical(workflow$column_mapping, before$column_mapping)
  expect_identical(workflow$taxon_id, 562L)
  expect_identical(workflow$organism_name, "Escherichia coli")
})

test_that("KIT-353 R1-3: a refusal that comes before the type is set also leaves the configuration as it was", {
  workflow <- kit353R13Session()
  suppressMessages(kit353R13Import(workflow, function(...) stop("refused")))
  expect_identical(workflow$config_list, list(globalParameters = list(workflow_type = "TMT")))
  expect_identical(workflow$state_manager$workflow_type, "TMT")
})

test_that("KIT-353 R1-3: the confirmation flow's own restore also puts back the state owner's type and the column mapping", {
  workflow <- kit353R13Session()
  kept <- snapshotProtDesignImportState(workflow)
  workflow$state_manager$setWorkflowType("LFQ")
  workflow$column_mapping <- list(quantity_col = "Intensity")
  workflow$design_matrix <- data.frame(Run = "L1")
  restoreProtDesignImportState(workflow, kept)
  expect_identical(workflow$state_manager$workflow_type, "TMT")
  expect_identical(workflow$column_mapping$quantity_col, "Abundance")
  expect_identical(workflow$design_matrix, data.frame(Run = "T1", group = "A"))
})

test_that("KIT-353 R1-3 (I353R-01): a refused import puts back the session's RUV control list that the folder's list replaced", {
  testthat::local_mocked_bindings(protDesignFastaSource = function(...) list(file = NULL))
  workflow <- kit353R13Session()
  workflow$ruv_control_list <- "S1"
  result <- suppressMessages(runProtDesignImportObserverShell(workflowData = workflow, experimentPaths = list(),
    importPath = "unused", taxonId = 9606L, organismName = "Homo sapiens", session = NULL,
    resolveImportArtifacts = function(importPath, selectedFastaPath) list(ok = TRUE, designFile = "d",
      dataClnFile = "c", contrastFile = "k"),
    loadImportedArtifacts = function(workflowData, experimentPaths, designFile, dataClnFile, contrastFile) {
      list(importedDesign = data.frame(Run = "L1", group = "B"),
        importedDataCln = data.frame(Protein.Ids = "P1", Run = "L1", Intensity = 2),
        importedContrasts = data.frame(contrasts = "groupA-groupB"), importedControlList = c("P1", "P2"))
    },
    runImportConfirmationFlow = function(workflowData, experimentPaths, importArtifacts, importedArtifacts, taxonId,
        organismName, session, qcTrigger, designImported = NULL) {
      runProtDesignImportConfirmationFlowNow(workflowData, experimentPaths, importArtifacts, importedArtifacts,
        taxonId, organismName, session, qcTrigger, "done", "importing_design",
        hydrateFastaSidecar = function(...) invisible(NULL), hydrateUniprotSidecar = function(...) invisible(NULL),
        initializeWorkflowState = function(...) "LFQ",
        buildStateCheckpointFn = function(...) stop("checkpoint refused"),
        completePostCheckpointFn = function(...) invisible(NULL))
    },
    showNotification = function(...) invisible(NULL), removeNotification = function(...) invisible(NULL)))
  expect_false(result$ok)
  expect_match(result$errorMessage, "checkpoint refused", fixed = TRUE)
  expect_identical(workflow$ruv_control_list, "S1")
})

test_that("KIT-353 R1-3: a successful import keeps what it set", {
  workflow <- kit353R13Session()
  suppressMessages(kit353R13Import(workflow, function(workflowData, importedArtifacts, taxonId, organismName, ...) {
    initializeProtDesignImportedWorkflowState(workflowData, importedArtifacts$importedDesign,
      importedArtifacts$importedDataCln, importedArtifacts$importedContrasts, taxonId, organismName)
  }))
  expect_identical(workflow$state_manager$workflow_type, "LFQ")
  expect_identical(workflow$design_matrix$Run, "L1")
  expect_identical(workflow$taxon_id, 9606L)
  expect_identical(workflow$organism_name, "Homo sapiens")
})
