# The installed application (worker): running the normalisation and the correlation filter again with the same settings.
# The reused (cache hit) results must leave a table that Export, differential analysis and Save accept, equal to the first
# run's, in every omic; a table that is not the last normalisation's stays refused.

library(testthat)

uxrHash <- function(value) digest::digest(value, algo = "sha256")

#' Three rounds of the lipidomics or metabolomics tab on the worker: each round the normalisation and then `after`
#' (`filter` or `skip`), the guards, and the differential analysis.
uxrOmics <- function(omic, ruv_mode, after) {
  lipid <- identical(omic, "lipidomics")
  binding <- omicsDeclarationBindings()[[omic]]
  fixture <- (if (lipid) lipidDeclarationsOwner else metabDeclarationsOwner)(withr::local_tempdir(.local_envir = parent.frame()))
  withr::defer(closeDIAStateAdapter(fixture$owner), envir = parent.frame())
  probe <- new.env()
  omicsManagedChainMocks(fixture, probe)
  assays <- names(methods::slot(fixture$object, binding$data_slot))
  id_column <- methods::slot(fixture$object, binding$id_slot)
  ids <- stats::setNames(lapply(assays, function(assay) methods::slot(fixture$object, binding$data_slot)[[assay]][[id_column]]), assays)
  rounds <- new.env(parent = emptyenv())
  suppressWarnings(suppressMessages(utils::capture.output(shiny::testServer(omicsTabServer(fixture, omic, probe, TRUE), {
    owner <- fixture$owner
    workflow <- fixture$workflow
    do.call(session$setInputs, utils::modifyList(omicsTabInputs(), list(ruv_mode = ruv_mode)))
    session$setInputs(`intensity-intensity_cutoff_percentile` = 1, `intensity-proportion_below_cutoff` = 0.5, `intensity-apply_filter` = 1)
    session$flushReact()
    session$setInputs(`duplicates-resolve_duplicates` = 1)
    session$flushReact()
    commitWorkflowOmicsStoreStep(owner, paste0(binding$prefix, "_qc_finalize"), paste0(binding$prefix, "_qc_complete"), list(), "QC complete")
    norm <- session$userData$probe_norm
    norm$itsd_selections <- stats::setNames(lapply(assays, function(assay) 1:2), assays)
    norm$itsd_candidate_ids <- ids
    norm$assay_names <- assays
    addLog <- function(entry) probe$log <- c(probe$log, entry)
    for (round in 1:3) {
      session$setInputs(run_normalization = round)
      session$flushReact()
      if (identical(after, "filter")) {
        session$setInputs(apply_correlation_filter = round)
        session$flushReact()
      } else {
        skipOmicNormCorrelation(workflow, norm, addLog, omicGuiConfig(omic))
        session$flushReact()
      }
      head <- getWorkflowStateReference(owner)
      object <- readWorkflowOmicsState(binding, owner, head)
      refused <- function(code) tryCatch({ code; "" }, error = function(e) conditionMessage(e))
      daData <- session$userData$probe_da
      session$setInputs(run_da = round)
      session$flushReact()
      rounds[[as.character(round)]] <- list(state = owner$current_state,
        table = uxrHash(methods::slot(object, binding$data_slot)),
        export = refused(assertOmicNormHeadIsResult(binding, owner, norm, "export")),
        save = refused(assertWorkflowSummaryHeadFinal(workflow, omic)),
        da_fallback = omicDaFallbackHeadNormalised(workflow, binding),
        da = workflowDaResultStatus(owner))
    }
    # not weakened: another normalisation, then the earlier filtered table is not its result; Quality Control's neither
    earlier <- getWorkflowStateReference(owner)
    session$setInputs(log_offset = 2)
    session$setInputs(run_normalization = 4)
    session$flushReact()
    rounds$earlier_after_other <- omicNormDerivesFromCurrentRun(binding, owner, earlier)
    selectWorkflowStateReference(owner, paste0(binding$prefix, "_qc_complete"))
    rounds$qc_save <- tryCatch({ assertWorkflowSummaryHeadFinal(workflow, omic); "" }, error = function(e) conditionMessage(e))
    rounds$qc_derives <- omicNormDerivesFromCurrentRun(binding, owner, getWorkflowStateReference(owner))
  }))))
  rounds$probe <- probe
  rounds
}

uxrExpectRounds <- function(rounds, label) {
  for (round in 1:3) {
    info <- paste(label, "round", round, paste(utils::tail(rounds$probe$log, 4), collapse = " | "))
    expect_identical(rounds[[as.character(round)]]$export, "", info = info)
    expect_identical(rounds[[as.character(round)]]$save, "", info = info)
    expect_true(rounds[[as.character(round)]]$da_fallback, info = info)
    expect_identical(rounds[[as.character(round)]]$da, "current", info = info)
    expect_identical(rounds[[as.character(round)]][c("state", "table")], rounds[["1"]][c("state", "table")], info = info)
  }
  expect_false(rounds$earlier_after_other, info = label)
  expect_false(rounds$qc_derives, info = label)
  expect_match(rounds$qc_save, "not the result of the last normalisation", info = label)
}

for (omic in c("lipidomics", "metabolomics")) {
  for (case in list(c("manual", "filter"), c("manual", "skip"), c("skip", "filter"))) {
    test_that(paste("worker, same settings three times:", omic, "RUV", case[[1L]], "then correlation", case[[2L]]), {
      skip_if_not(workflowOwnerCapable())
      uxrExpectRounds(uxrOmics(omic, case[[1L]], case[[2L]]), paste(omic, case[[1L]], case[[2L]]))
    })
  }
}

test_that("worker, same settings three times: transcriptomics normalisation, then Save and differential expression", {
  fixture <- module_ci_trx_project(module_ci_trx_corpus())
  probe <- new.env()
  omicsManagedChainMocks(fixture, probe)
  testthat::local_mocked_bindings(showNotification = function(...) invisible(NULL), .package = "shiny")
  rounds <- new.env(parent = emptyenv())
  suppressWarnings(suppressMessages(utils::capture.output(shiny::testServer(module_ci_trx_tabs_server(fixture, TRUE), {
    owner <- fixture$owner
    session$setInputs(`norm-ruv_mode` = "manual", `norm-ruv_k` = 1L, `norm-ruv_percentage` = 10)
    for (round in 1:3) {
      session$setInputs(`norm-run_normalization` = round)
      session$flushReact()
      session$setInputs(`de-da_q_val_thresh` = 0.05, `de-treat_lfc_cutoff` = 1, `de-run_da_analysis` = round)
      session$flushReact()
      object <- readWorkflowOmicsState(transcriptomicsDeclarationBinding, owner, getWorkflowStateReference(owner))
      rounds[[as.character(round)]] <- list(state = owner$current_state, table = uxrHash(list(object@count_data, object@design_matrix)),
        save = tryCatch({ assertWorkflowSummaryHeadFinal(fixture$workflow, "transcriptomics"); "" }, error = function(e) conditionMessage(e)),
        da = workflowDaResultStatus(owner))
    }
  }))))
  for (round in 1:3) {
    expect_identical(rounds[[as.character(round)]]$state, "trx_ruvs")
    expect_identical(rounds[[as.character(round)]]$save, "", info = paste("round", round))
    expect_identical(rounds[[as.character(round)]]$da, "current", info = paste("round", round))
    expect_identical(rounds[[as.character(round)]]$table, rounds[["1"]]$table, info = paste("round", round))
  }
})

#' Three rounds of the proteomics normalisation tab on the worker, then the guards and the differential analysis' table.
uxrProt <- function(make, mode, extra = character()) {
  fixture <- make(parent.frame())
  probe <- new.env()
  log <- new.env(parent = emptyenv())
  protNormW3Notices(log, fixture$root, env = parent.frame())
  protNormW3Managed(fixture, probe, env = parent.frame())
  click <- protNormW3Clicker()
  rounds <- new.env(parent = emptyenv())
  protNormCoreQuiet(utils::capture.output(shiny::testServer(mod_prot_norm_server, args = list(
    workflow_data = fixture$workflow, experiment_paths = fixture$paths, omic_type = "proteomics", experiment_label = "core"), {
    do.call(session$setInputs, protNormW3Inputs(mode))
    for (round in 1:3) {
      for (button in c("run_normalization", "apply_correlation_filter", extra)) {
        click(button)(session)
        session$flushReact()
      }
      manager <- fixture$manager
      head <- manager$current_state
      object <- protNormCoreQuiet(withDIAStateScope(manager, function() manager$getState(head)))
      rounds[[as.character(round)]] <- list(state = head, table = uxrHash(object@protein_quant_table),
        save = tryCatch({ assertWorkflowSummaryHeadFinal(fixture$workflow, "proteomics"); "" }, error = function(e) conditionMessage(e)),
        notes = log$notes)
    }
  })))
  rounds
}

uxrExpectProt <- function(rounds, label) {
  for (round in 1:3) {
    info <- paste(label, "round", round, paste(utils::tail(rounds[[as.character(round)]]$notes, 4), collapse = " | "))
    expect_identical(rounds[[as.character(round)]]$save, "", info = info)
    expect_identical(rounds[[as.character(round)]][c("state", "table")], rounds[["1"]][c("state", "table")], info = info)
    expect_false(any(grepl("[error", rounds[[as.character(round)]]$notes, fixed = TRUE)), info = info)
  }
}

for (mode in c("skip", "manual")) {
  test_that(paste("worker, same settings three times: proteomics DIA, RUV", mode), {
    skip_if_not(workflowOwnerCapable())
    uxrExpectProt(uxrProt(protNormCoreOwner, mode), paste("DIA", mode))
  })
  test_that(paste("worker, same settings three times: proteomics DIA with limpa, RUV",
    if (identical(mode, "manual")) "covariates" else mode), {
    skip_if_not(workflowOwnerCapable())
    uxrExpectProt(uxrProt(protNormW1LimpaOwner, if (identical(mode, "manual")) "covariates" else "skip",
      if (identical(mode, "manual")) "apply_ruv_covariates"), paste("limpa", mode))
  })
}
