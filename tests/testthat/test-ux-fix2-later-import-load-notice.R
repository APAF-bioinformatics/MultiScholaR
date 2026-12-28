library(testthat)

# The notice that the data of another project's folder are now this project's data ends when a saved session is loaded,
# in every omic. A load that is refused changes nothing, so the notice stays. Synthetic data only.

local({
  for (file in c("test-workflow-omics-sessions.R", "test-ux-fix2-omics-session.R", "test-ux-fix2-session-h2.R",
    "test-ux-fix2-rna-session.R", "test-prot-07b-da-handlers-compat.R")) {
    for (e in parse(testthat::test_path(file))) {
      if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, parent.frame(2L))
    }
  }
})

# What a design import of another project's folder raises in `session`.
raiseNotice <- function(session) {
  shiny::withReactiveDomain(session, noteOmicsDesignOtherFolderData(tempfile("other"), tempfile("own"),
    notify = function(...) NULL))
}

# Run `code` and give back the ids of the notices it removed.
removedBy <- function(code) {
  removed <- character()
  testthat::local_mocked_bindings(removeNotification = function(id, ...) removed <<- c(removed, id),
    .package = "shiny")
  force(code)
  removed
}

for (omic in c("lipidomics", "metabolomics")) {
  case <- omicsSessionCase(omic)
  for (route in c("archive", "rds")) {
    test_that(sprintf("%s, %s: only a load that succeeds removes the other-folder notice", omic, route), {
      skip_if_not(workflowOwnerCapable())
      root <- withr::local_tempdir()
      paths <- h2Project(case, file.path(root, "a"))
      h2Export(case, paths)
      file <- if (identical(route, "rds")) {
        file.path(paths$source_dir, paste0(case$prefix, "_filtered_session_data_latest.rds"))
      } else {
        readDIANativeLatestPath(file.path(paths$source_dir, "filtered_session_latest.json"))
      }
      bad <- file.path(root, if (identical(route, "rds")) "bad.rds" else "bad.msdia.tar")
      writeLines("not a session", bad)
      press <- function(chosen) {
        session <- omicsOwnerSession()
        workflow <- omicsSessionWorkflow(case, paths$source_dir, session, commit = FALSE)
        workflow$tab_status <- omicsParityStatus()
        testthat::local_mocked_bindings(showNotification = quietFn, showModal = quietFn, updateSelectInput = quietFn,
          updateTextAreaInput = quietFn, .package = "shiny")
        status <- NULL
        raiseNotice(session)
        removed <- removedBy(status <- shiny::withReactiveDomain(session, loadOmicDaSession(session, workflow,
          new.env(), paths, omicGuiConfig(omic)$da, omicGuiConfig(omic)$binding$binding, chosen = chosen,
          replace = TRUE, open_project = "Owner test"))$status)
        list(status = status, removed = removed)
      }
      refused <- press(bad)
      expect_identical(refused$status, "error")
      expect_false("design_folder_data" %in% refused$removed)
      loaded <- press(file)
      expect_identical(loaded$status, "success")
      expect_true("design_folder_data" %in% loaded$removed)
    })
  }
}

test_that("transcriptomics: only a load that succeeds removes the other-folder notice", {
  trx_fix$trxSessionSkip()
  root <- withr::local_tempdir()
  exported <- trx_fix$project(root)
  trx_fix$trxSessionExport(exported)
  empty <- trx_fix$trxSessionEmptyProject(file.path(root, "empty"))
  bad <- file.path(root, "bad.msdia.tar")
  writeLines("not a session", bad)
  press <- function(chosen) {
    status <- NULL
    raiseNotice(empty$session)
    removed <- removedBy(status <- shiny::withReactiveDomain(empty$session, load_into(empty, chosen))$status)
    list(status = status, removed = removed)
  }
  refused <- press(bad)
  expect_identical(refused$status, "error")
  expect_false("design_folder_data" %in% refused$removed)
  loaded <- press(archive_of(exported))
  expect_identical(loaded$status, "success")
  expect_true("design_folder_data" %in% loaded$removed)
})

test_that("proteomics: only a load that succeeds removes the other-folder notice", {
  held <- mget(c("contrasts_tbl", "config_list", "uniprot_dat_cln"), envir = .GlobalEnv, ifnotfound = list(NULL))
  withr::defer(for (name in names(held)) {
    if (is.null(held[[name]])) suppressWarnings(rm(list = name, envir = .GlobalEnv)) else
      assign(name, held[[name]], envir = .GlobalEnv)
  })
  object <- make_mock_protein_da_object(args = list(deAnalysisParameters = list(formula_string = "~ 0 + group")))
  saved <- list(export_timestamp = Sys.time(), r6_current_state_name = "correlation_filtered",
    r6_complete_states = list(raw_data_s4 = object, correlation_filtered = object),
    r6_state_history = c("raw_data_s4", "correlation_filtered"), final_protein_count = 2L, final_sample_count = 2L,
    contrasts_tbl = data.frame(contrasts = "groupA-groupB", full_format = "A_vs_B=groupA-groupB"),
    design_matrix = object@design_matrix, config_list = list(globalParameters = list(workflow_type = "DIA")),
    current_s4_object = object)
  testthat::local_mocked_bindings(showNotification = function(...) invisible(NULL),
    withProgress = function(message, value, expr) force(expr), incProgress = function(...) invisible(NULL),
    updateTextAreaInput = function(...) invisible(NULL), .package = "shiny")
  press <- function(with_file) {
    source_dir <- withr::local_tempdir()
    if (with_file) saveRDS(saved, file.path(source_dir, "filtered_session_data_latest.rds"))
    manager <- new.env(parent = emptyenv())
    manager$states <- list()
    manager$state_history <- character()
    workflow <- shiny::reactiveValues(state_manager = manager,
      tab_status = list(normalization = "pending", differential_expression = "locked"))
    module <- make_prot_da_load_session_module(shiny::reactiveValues(), workflow, list(source_dir = source_dir))
    loaded <- FALSE
    removed <- removedBy(shiny::testServer(module, {
      raiseNotice(session)
      session$setInputs(load_filtered_session = 1)
      session$flushReact()
      loaded <<- !is.null(shiny::isolate(workflow$session_reloaded))
    }))
    list(loaded = loaded, removed = removed)
  }
  refused <- press(FALSE)
  expect_false(refused$loaded)
  expect_false("design_folder_data" %in% refused$removed)
  loaded <- press(TRUE)
  expect_true(loaded$loaded)
  expect_true("design_folder_data" %in% loaded$removed)
})

test_that("proteomics peptide checkpoint: only an open that succeeds removes the other-folder notice", {
  recipe <- readWorkflowCheckpointRecipe("small")
  recipe$n_proteins <- 8L
  recipe$n_samples <- 8L
  recipe$peptides_per_protein <- 4L
  recipe$forms_per_peptide <- 2L
  object <- makeWorkflowCheckpointPeptide(recipe)
  root <- withr::local_tempdir()
  paths <- list(source_dir = file.path(root, "source"), peptide_qc_dir = file.path(root, "peptide"))
  lapply(paths, dir.create)
  native <- WorkflowState$new(audit_enabled = FALSE)
  native$setWorkflowType("DIA")
  native$saveState("intensity_filtered", object, list(), "before")
  workflow <- shiny::reactiveValues(state_manager = native, data_tbl = object@peptide_data,
    data_cln = object@peptide_data, data_type = "peptide", data_format = "diann",
    config_list = list(globalParameters = list(workflow_type = "DIA")), design_matrix = object@design_matrix,
    column_mapping = list(run_col = "Run", protein_col = "Protein.Group", peptide_col = "Stripped.Sequence",
      raw_quantity_col = "Precursor.Quantity", norm_quantity_col = "Precursor.Normalised"))
  shiny::testServer(function(input, output, session) {}, {
    session$userData$peptide_checkpoint_design <- function() list(design_matrix = object@design_matrix,
      groups = unique(object@design_matrix$group), factors = character(), contrasts = data.frame(),
      removed_samples = character(), formula = "~ 0 + group")
    publication <- saveDIAPeptideCheckpoint(workflow, session, paths)
    raiseNotice(session)
    invalid <- file.path(root, "bad.msdia.tar")
    writeLines("invalid", invalid)
    refused <- removedBy(expect_error(openDIAPeptideCheckpoint(invalid, workflow, session, paths)))
    expect_false("design_folder_data" %in% refused)
    opened <- removedBy(openDIAPeptideCheckpoint(publication$archive_path, workflow, session, paths))
    expect_true("design_folder_data" %in% opened)
    closeDIAStateAdapter(workflow$state_manager)
  })
})
