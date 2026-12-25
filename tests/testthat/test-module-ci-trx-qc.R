# KIT-096 MCI-028: the transcriptomics QC tab: the expression-filter sub-tab (KIT-095's trx_expression_filter, its counts
# metrics, the filtering figure, the raw-logCPM PCA and RLE) and the lipid QC finalise under the transcriptomics profile
# (trx_qc_finalize; since KIT-104 W6 the shared finalise under the transcriptomics configuration). In process through the
# wrappers, managed through the worker.

#' The QC tab's sub-modules, as the QC orchestrator starts them, with the runner when managed. The filter sub-tab's
#' displayed values are kept on the session for the test.
trxQcTabServer <- function(fixture, managed) {
  force(fixture)
  force(managed)
  function(input, output, session) {
    if (managed) {
      runner <- installWorkflowOmicsActions(session, fixture$workflow, "transcriptomics", "kit096", fixture$paths)
      runner$progress <- function(message) list(set = function(...) invisible(NULL), inc = function(...) invisible(NULL), close = function() invisible(NULL))
    }
    session$userData$shown <- mod_trx_qc_filter_server("filter", fixture$workflow, "transcriptomics", "kit096")
    mod_omic_qc_finalize_server("finalize", fixture$workflow, "transcriptomics", "kit096", omicGuiConfig("transcriptomics"))
  }
}

#' Apply the filter, then finalise; returns what the filter sub-tab shows and the finalise's text.
trxQcTabJourney <- function(fixture, managed) {
  out <- new.env(parent = emptyenv())
  suppressWarnings(suppressMessages(utils::capture.output(shiny::testServer(trxQcTabServer(fixture, managed), {
    session$setInputs(`filter-apply_filter` = 1L)
    session$flushReact()
    out$shown <- shiny::isolate(session$userData$shown())
    out$filter_text <- output$`filter-filter_results`
    session$setInputs(`finalize-finalize_qc` = 1L)
    session$flushReact()
    out$finalize_text <- output$`finalize-finalize_results`
  }))))
  as.list(out)
}

test_that("MCI-028.1 in process the filter commits trx_expression_filtered and the finalise trx_qc_complete; the record is valid", {
  skip_if_not(workflowOwnerCapable())
  skip_if_not_installed("edgeR")
  fixture <- trxDeclarationsOwner(withr::local_tempdir(), module_ci_trx_corpus())
  withr::defer(closeDIAStateAdapter(fixture$owner))
  owner <- fixture$owner
  before <- trxAssayInputs(fixture$object)
  kernel <- trxExpressionFilter(before$counts, before$group)
  out <- trxQcTabJourney(fixture, managed = FALSE)
  expect_identical(owner$getHistory(), c("initial", "trx_raw_data_s4", "trx_expression_filtered", "trx_qc_complete"))
  expect_identical(fixture$workflow$tab_status$quality_control, "complete")
  # The counts at each step, the zero-variance step included, are the kernel's.
  expect_identical(out$shown$counts, list(before = nrow(before$counts), after_filter_by_expr = sum(kernel$keep_expr),
    after_zero_variance = sum(kernel$keep_var)))
  expect_match(out$filter_text, "same count in every sample", fixed = TRUE)
  filtered <- trxAssayInputs(withWorkflowStateScope(owner, function() readTrxWorkflowState(owner, "trx_expression_filtered")))
  expect_identical(out$shown$metrics, trxFilteringMetrics(withWorkflowStateScope(owner, function() readTrxWorkflowState(owner, "trx_expression_filtered"))))
  expect_identical(names(out$shown$metrics$library_size), colnames(filtered$counts))
  raw <- trxTmmLogCpm(filtered$counts, filtered$design$group)$log_cpm_raw
  expect_identical(out$shown$stats$pca, trxPcaStats(raw, trxFigureDesign(filtered)))
  expect_identical(out$shown$stats$rle, trxRleStats(raw, trxFigureDesign(filtered)))
  expect_s3_class(trxQcFilteringFigure(out$shown$counts, out$shown$metrics), "ggplot")
  expect_match(out$finalize_text, "Quality control finished", fixed = TRUE)
  expect_true(validateWorkflowAnalysisRecord(buildWorkflowAnalysisRecord(owner))$valid)
})

test_that("MCI-028.2 the QC tab's filter mask on a GUI-built design is identical to the journey's mask on the same summed design", {
  skipWithoutTrxDeclReference()
  reference <- trxDeclReference("trx_edge_12")
  fixture <- module_ci_trx_fixture_owner()
  built <- module_ci_trx_designed(fixture, reference$dir)
  owner <- fixture$workflow$state_manager
  out <- trxQcTabJourney(list(workflow = fixture$workflow, paths = fixture$paths), managed = FALSE)
  expect_identical(owner$current_state, "trx_qc_complete")
  filtered <- trxAssayInputs(withWorkflowStateScope(owner, function() readTrxWorkflowState(owner, "trx_expression_filtered")))$counts
  # KIT-128 W4 (b396a2e62) made the design step sum the corpus's technical replicates, so the GUI-built state holds the
  # biological samples, not the corpus's runs, and the KIT-040 reference (computed on the runs) is not its comparator.
  # As MCI-027.2 does (KIT-355), the KIT-095 journey runs the same filter on the same corpus and the design the builder
  # saved, with the technical replicates summed as the design step does; the genes kept, their order and every count
  # are the journey's. The GUI keeps the counts file's order of the units, so the columns are compared by name.
  journey <- trxDeclarationsOwner(withr::local_tempdir(), reference$dir, design = built$design_matrix,
    technical_replicate_id = "tech_rep_group", sum_technical = TRUE)
  withr::defer(closeDIAStateAdapter(journey$owner))
  expected <- suppressWarnings(suppressMessages(runTrxReferenceExpressionFilter(journey$owner, list())))
  journey_counts <- trxAssayInputs(withWorkflowStateScope(journey$owner, function() readTrxWorkflowState(journey$owner, "trx_expression_filtered")))$counts
  expect_setequal(colnames(filtered), colnames(journey_counts))
  expect_identical(trxDeclSha(filtered[, colnames(journey_counts)]), trxDeclSha(journey_counts))
  expect_identical(out$shown$counts$after_filter_by_expr, expected$value$counts$after_filter_by_expr)
  expect_identical(out$shown$counts$after_zero_variance, nrow(filtered))
})

test_that("MCI-028.3 under a managed session the metrics and figures are the worker's, and equal the in-process ones", {
  skip_if_not(workflowOwnerCapable())
  skip_if_not_installed("edgeR")
  in_process <- trxDeclarationsOwner(file.path(withr::local_tempdir(), "in-process"), module_ci_trx_corpus())
  withr::defer(closeDIAStateAdapter(in_process$owner))
  expected <- trxQcTabJourney(in_process, managed = FALSE)
  fixture <- trxDeclarationsOwner(file.path(withr::local_tempdir(), "managed"), module_ci_trx_corpus())
  withr::defer(closeDIAStateAdapter(fixture$owner))
  probe <- new.env()
  omicsManagedChainMocks(fixture, probe)
  out <- trxQcTabJourney(fixture, managed = TRUE)
  expect_true(all(c("trx_expression_filter", "trx_qc_figures", "trx_filtering_metrics") %in% probe$operations), info = paste(probe$operations, collapse = " "))
  expect_true(all(probe$statuses == "delivered"))
  expect_identical(fixture$owner$getHistory(), in_process$owner$getHistory())
  expect_identical(out$shown, expected$shown)
  expect_identical(out$filter_text, expected$filter_text)
  # The worker staged the raw figures for the QC directory.
  expect_true(all(file.exists(file.path(fixture$paths$gene_qc_dir, c("trx_raw_pca.png", "trx_raw_rle.png")))))
})

test_that("MCI-028.4 the QC tab under the transcriptomics profile: the filter and finalise sub-tabs, the orchestrator's class", {
  html <- htmltools::renderTags(mod_omic_qc_ui("qc", omicGuiConfig("transcriptomics")))$html
  expect_match(html, "Transcriptomics Quality Control", fixed = TRUE)
  # KIT-104 W6: the profile's QC tabs are the shared shell's tabset under the transcriptomics configuration.
  tabs <- htmltools::renderTags(omicQcTabsetUi(shiny::NS("qc"), omicGuiConfig("transcriptomics"), "TRANSCRIPTOMICS"))$html
  expect_match(tabs, "Expression Filter", fixed = TRUE)
  expect_match(tabs, "Finalize QC", fixed = TRUE)
  expect_match(tabs, "qc-filter-apply_filter", fixed = TRUE)
  expect_match(tabs, "qc-s4_finalize-finalize_qc", fixed = TRUE)
  # KIT-341: the shared duplicates and sample tabs and the before-and-after tab join the filter; no intensity filter or ITSD tab.
  expect_false(grepl("Intensity Filter|Internal Standard", tabs))
  # The finalise shows no per-assay table for the one count table.
  expect_false(grepl("assay_stats_table", tabs, fixed = TRUE))
})

test_that("KIT-101 F-11: the expression filter before any imported state refuses with a message naming what is missing", {
  skip_if_not(workflowOwnerCapable())
  notes <- character()
  testthat::local_mocked_bindings(showNotification = function(ui, ..., type = "default") {
    notes <<- c(notes, paste0("[", type, "] ", ui))
    invisible(NULL)
  }, .package = "shiny")
  paths <- list(source_dir = withr::local_tempdir())
  suppressMessages(shiny::testServer(function(input, output, session) {
    # The session's owner as the transcriptomics module creates it at start, before the import.
    workflow_data <- shiny::reactiveValues(state_manager = NULL, config_list = list(), tab_status = list())
    workflow_data$state_manager <- createWorkflowSessionOwner(workflow_data, paths, session, omic_type = "transcriptomics")
    session$userData$owner <- workflow_data$state_manager
    mod_trx_qc_filter_server("filter", workflow_data, "transcriptomics", "kit101")
  }, {
    session$setInputs(`filter-apply_filter` = 1L)
    expect_identical(diaStateHistory(session$userData$owner), "initial")
  }))
  expect_identical(notes, "[warning] Please import the count data before applying the expression filter.")
})

test_that("KIT-101 F-17: a filter click made before the QC sub-modules start is not run when they start", {
  skip_if_not(workflowOwnerCapable())
  skip_if_not_installed("edgeR")
  fixture <- trxDeclarationsOwner(withr::local_tempdir(), module_ci_trx_corpus())
  withr::defer(closeDIAStateAdapter(fixture$owner))
  owner <- fixture$owner
  workflow <- fixture$workflow
  # Before the design the QC tab has no state, so its sub-modules wait for the design's trigger (mod_lipid_qc_server).
  workflow$state_manager <- NULL
  suppressWarnings(suppressMessages(utils::capture.output(shiny::testServer(function(input, output, session) {
    session$userData$trigger <- shiny::reactiveVal(NULL)
    mod_omic_qc_server("qc", workflow, fixture$paths, "transcriptomics", "kit101", session$userData$trigger,
      config = omicGuiConfig("transcriptomics"))
  }, {
    session$setInputs(`qc-filter-apply_filter` = 1L)
    # The design is saved: the state exists and the trigger starts the sub-modules.
    workflow$state_manager <- owner
    session$userData$trigger(TRUE)
    session$flushReact()
    expect_identical(owner$getHistory(), c("initial", "trx_raw_data_s4"))
    # A click after the start runs the filter.
    session$setInputs(`qc-filter-apply_filter` = 2L)
    expect_identical(owner$getHistory(), c("initial", "trx_raw_data_s4", "trx_expression_filtered"))
  }))))
})

test_that("KIT-101 F-24: a trx QC revert or finalise click made before the QC sub-modules start is not run when they start", {
  skip_if_not(workflowOwnerCapable())
  skip_if_not_installed("edgeR")
  design <- c("initial", "trx_raw_data_s4")
  after_click <- list(`filter-revert_filter` = list(history = design, qc = "pending"),
    `s4_finalize-finalize_qc` = list(history = c(design, "trx_qc_complete"), qc = "complete"))
  for (button in names(after_click)) {
    fixture <- trxDeclarationsOwner(withr::local_tempdir(), module_ci_trx_corpus())
    owner <- fixture$owner
    workflow <- fixture$workflow
    # Revert stops at the saved design, so its button gets a later step to take back.
    before <- design
    if (grepl("revert", button)) {
      owner$saveState("trx_expression_filtered", readTrxWorkflowState(owner, getWorkflowStateReference(owner)),
        workflow$config_list, "a later step")
      before <- c(design, "trx_expression_filtered")
    }
    # As in the F-17 block: before the design the QC tab has no state, so its sub-modules wait for the design's trigger.
    workflow$state_manager <- NULL
    out <- new.env(parent = emptyenv())
    suppressWarnings(suppressMessages(utils::capture.output(shiny::testServer(function(input, output, session) {
      session$userData$trigger <- shiny::reactiveVal(NULL)
      mod_omic_qc_server("qc", workflow, fixture$paths, "transcriptomics", "kit101", session$userData$trigger,
        config = omicGuiConfig("transcriptomics"))
    }, {
      click <- function(value) do.call(session$setInputs, stats::setNames(list(value), paste0("qc-", button)))
      click(1L)
      workflow$state_manager <- owner
      session$userData$trigger(TRUE)
      session$flushReact()
      out$at_start <- list(history = owner$getHistory(), qc = workflow$tab_status$quality_control)
      # G1-34: the Undo asks first.
      revert <- grepl("revert", button)
      click(2L)
      if (startsWith(button, "s4_finalize") && omicQcNoFilterApplied(owner, "transcriptomics")) {
        session$setInputs(`qc-s4_finalize-finalize_without_filter` = 1L) # G1-32: the question is answered
      }
      if (revert) do.call(session$setInputs, stats::setNames(list(1L), paste0("qc-", button, "_confirm")))
      out$after_click <- list(history = owner$getHistory(), qc = workflow$tab_status$quality_control)
    }))))
    closeDIAStateAdapter(owner)
    expect_identical(out$at_start, list(history = before, qc = "pending"), info = button)
    # A click after the start runs as before.
    expect_identical(out$after_click, after_click[[button]], info = button)
  }
})
