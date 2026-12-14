# KIT-370: the "DIA peptide checkpoints" panel follows the route held on the state owner.

kit370Setup <- function(envir = parent.frame()) {
  seen <- new.env()
  seen$events <- character()
  testthat::local_mocked_bindings(
    show = function(id, ...) { seen$events <- c(seen$events, paste0("show:", id)); invisible(NULL) },
    hide = function(id, ...) { seen$events <- c(seen$events, paste0("hide:", id)); invisible(NULL) },
    .package = "shinyjs", .env = envir)
  owner <- new.env()
  owner$workflow_type <- "LFQ" # WorkflowState's default before any import
  workflow_data <- shiny::reactiveValues(
    native_session_restored = NULL, tab_status = list(setup_import = "pending", design_matrix = "pending"),
    state_manager = owner, processing_log = list(), state_update_trigger = NULL)
  module <- function(id) {
    shiny::moduleServer(id, function(input, output, session) {
      protPeptideCheckpointServer(input, output, session,
        list(workflow_data = workflow_data, experiment_paths = list(), qc_trigger = function(...) NULL))
    })
  }
  # The real write order of an import: the owner type, then processing_log$setup_import, then the tab status.
  import <- function(type, design = "pending") {
    owner$workflow_type <- type
    workflow_data$processing_log <- list(setup_import = format(Sys.time(), "%H:%M:%OS6"))
    workflow_data$tab_status <- list(setup_import = "complete", design_matrix = design)
  }
  last <- function(id) {
    e <- grep(paste0(":", id, "$"), seen$events, value = TRUE)
    if (length(e)) sub(paste0(":", id, "$"), "", e[length(e)]) else NA_character_
  }
  list(module = module, import = import, last = last, workflow_data = workflow_data)
}

test_that("KIT-370 first screen: owner type LFQ with the import pending shows the panel with Save hidden", {
  k <- kit370Setup()
  shiny::testServer(k$module, {
    session$flushReact()
    expect_identical(k$last("peptide_checkpoint_panel"), "show")
    expect_identical(k$last("save_peptide_checkpoint"), "hide")
  })
})

test_that("KIT-370 a non-DIA import hides the whole panel", {
  for (type in c("LFQ", "TMT", "DIA_LIMPA")) {
    k <- kit370Setup()
    shiny::testServer(k$module, {
      k$import(type)
      session$flushReact()
      expect_identical(k$last("peptide_checkpoint_panel"), "hide", info = type)
      expect_identical(k$last("save_peptide_checkpoint"), "hide", info = type)
    })
  }
})

test_that("KIT-370 DIA shows the panel, and Save only once the design is complete", {
  k <- kit370Setup()
  shiny::testServer(k$module, {
    k$import("DIA", design = "pending")
    session$flushReact()
    expect_identical(k$last("peptide_checkpoint_panel"), "show")
    expect_identical(k$last("save_peptide_checkpoint"), "hide")
    k$import("DIA", design = "complete")
    session$flushReact()
    expect_identical(k$last("save_peptide_checkpoint"), "show")
  })
})

test_that("KIT-370 a re-import that changes the route changes the visibility, in both directions", {
  k <- kit370Setup()
  shiny::testServer(k$module, {
    k$import("DIA")
    session$flushReact()
    expect_identical(k$last("peptide_checkpoint_panel"), "show")
    Sys.sleep(0.01)
    k$import("LFQ") # the tab status is identical to the first import; only the owner type and the log changed
    session$flushReact()
    expect_identical(k$last("peptide_checkpoint_panel"), "hide")
    Sys.sleep(0.01)
    k$import("DIA")
    session$flushReact()
    expect_identical(k$last("peptide_checkpoint_panel"), "show")
    k$workflow_data$tab_status <- list(setup_import = "incomplete", design_matrix = "pending") # a reset
    session$flushReact()
    expect_identical(k$last("save_peptide_checkpoint"), "hide")
  })
})
