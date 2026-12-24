# KIT-306 (VAL-498): in DIA with limpa, a failed RUV covariates request leaves the normalisation tab unfinished. The correlation
# step does not complete the tab while the failure stands, and the differential analysis refuses, until the RUV step succeeds
# or the user chooses Skip RUV. The texts are drafts for the owner's wording pass (VAL-41). Each row that fails on the old code
# fails BY VALUE (the marker is absent, the status is "complete", the analysis runs).

k306Quiet <- function(code) suppressWarnings(suppressMessages(code))
k306Texts <- function() list(
  stopped = paste0("The normalisation is not finished: the RUV-III step did not run, so the RUV-III factors are not in the model. ",
    "Compute the RUV-III covariates again (with other settings if needed), or choose 'No removal of unwanted variation' at the top of the Normalization tab and press 'Compute RUV-III Covariates' to confirm that you go on without the correction."),
  correlation = paste0("The normalisation is not finished: the RUV-III step did not run. Compute the RUV-III covariates ",
    "again, or choose 'No removal of unwanted variation' at the top of the Normalization tab and press 'Compute RUV-III Covariates' to confirm, before the differential analysis."),
  da = paste0("The differential analysis cannot run yet: the RUV-III step did not run, so the RUV-III factors are not in the model. ",
    "Go back to the Normalization tab and compute the RUV-III covariates again, or choose 'No removal of unwanted variation' at the top of the Normalization tab and press 'Compute RUV-III Covariates' to confirm that you go on without the correction."))

#' The bus after the correlation step completed the tab (the state a covariates request starts from).
k306Bus <- function() {
  bus <- list2env(list(state_manager = list(workflow_type = "DIA_LIMPA"), design_matrix = data.frame(),
    tab_status = list(normalization = "complete", differential_expression = "pending")))
  bus
}

#' One press of "Compute RUV-III covariates" in process, the declaration stubbed: `ran` is the stub, `skipped_rebuild` the
#' head's RUV-state flag; `correlation` is the tab's flag.
k306Press <- function(bus, ran = function(...) stop("boom: too few control proteins"), mode = "covariates", correlation = TRUE,
                      audit = function(...) invisible(NULL), choice = function(...) NULL,
                      build = function(...) invisible(NULL)) {
  seen <- new.env()
  seen$notes <- list()
  seen$summary <- NULL
  testthat::local_mocked_bindings(
    runDIAReferenceRuvCovariates = function(settings, workflowData, normData, ...) {
      normData$best_k <- 1L
      normData$control_genes_index <- c(TRUE, FALSE, TRUE)
      normData$ruv_optimization_result <- list(best_percentage = 5, replicate_structure = "group")
      ran(settings, workflowData, normData)
      "accepted"
    },
    updateProtNormRuvAuditTrail = audit,
    workflowOmicsManagedActions = function(...) NULL,
    omicNormRuvHeadTechnicalReplicates = function(manager) FALSE,
    omicNormWarnRuvGrouping = function(...) invisible(NULL),
    omicNormRuvDesignChoice = choice,
    removeDiaLimpaRuvMarkers = function(...) invisible(NULL),
    protNormLimpaRebuildAtCorrelation = function(manager) FALSE,
    buildDiaLimpaCombinedQcFigure = build
  )
  output <- new.env()
  norm_data <- list2env(list(correlation_filtering_complete = correlation))
  k306Quiet(runProtNormRuvCovariatesObserver(list(ruv_mode = mode, color_variable = NULL, shape_variable = NULL), output, bus,
    norm_data, list(), "proteomics", "k306", function(reference) NULL, function() "group",
    renderTextFn = function(text) text,
    showNotificationFn = function(message, type = "default", duration = 5, ...) {
      seen$notes[[length(seen$notes) + 1L]] <- list(message = message, type = type)
      invisible(NULL)
    },
    messageFn = function(...) NULL))
  seen$summary <- output$ruv_covariates_summary
  seen
}

#' The stub's commit: the head is a RUV state once the request has run.
k306Commits <- function(settings, workflowData, normData) {
  state_manager <- workflowData$state_manager
  state_manager$current_state <- "ruv_covariates"
  workflowData$state_manager <- state_manager
  invisible(NULL)
}

# ---- 1. the failed request ----

test_that("KIT-306 T1: a failed RUV covariates request leaves the tab unfinished and says so once", {
  bus <- k306Bus()
  seen <- k306Press(bus)
  expect_true(isTRUE(bus$ruv_run_failed))
  expect_identical(bus$tab_status$normalization, "pending")
  expect_identical(bus$tab_status$differential_expression, "disabled")
  expect_match(seen$summary, "too few control proteins", fixed = TRUE)
  expect_identical(lengths(regmatches(seen$summary, gregexpr(k306Texts()$stopped, seen$summary, fixed = TRUE))), 1L)
  expect_identical(vapply(seen$notes, `[[`, "", "type"), "error")
  expect_match(seen$notes[[1L]]$message, k306Texts()$stopped, fixed = TRUE)
})

test_that("KIT-306 T2: the correlation step does not complete the tab while the failure stands", {
  bus <- k306Bus()
  k306Press(bus)
  testthat::local_mocked_bindings(
    readDIAStateMetadata = function(manager, reference = NULL) list(data = list(components = list(a = 1),
      metadata = list(proteins = 10L), dimensions = list(columns = c("id", "S1", "S2")), slots = list(protein_id_column = "id"))),
    commitDIAReferenceState = function(...) invisible(NULL),
    getDIAStateReference = function(...) "reference"
  )
  bus$state_manager <- list(workflow_type = "DIA_LIMPA", current_state = "normalized")
  output <- new.env()
  notes <- list()
  norm_data <- new.env()
  k306Quiet(completeProtNormCorrelationWorkflow(finalS4ForDe = "final", workflowData = bus, output = output,
    normData = norm_data, correlationThreshold = 0.8, skipped = FALSE,
    successNotification = "Correlation filtering completed! Ready for differential expression analysis.",
    completionMessage = "done", messagePrefix = "Correlation",
    showNotificationFn = function(message, type, duration) notes[[length(notes) + 1L]] <<- list(message = message, type = type),
    renderTextFn = function(text) text, messageFn = function(...) NULL))
  expect_identical(bus$tab_status$normalization, "pending")
  expect_identical(bus$tab_status$differential_expression, "disabled")
  expect_true(isTRUE(norm_data$correlation_filtering_complete))
  expect_false(grepl("Ready for differential", output$correlation_filter_summary, fixed = TRUE))
  expect_match(output$correlation_filter_summary, k306Texts()$correlation, fixed = TRUE)
  expect_identical(notes[[1L]]$message, k306Texts()$correlation)
  expect_identical(notes[[1L]]$type, "warning")
})

test_that("KIT-306 T3: the differential analysis refuses while the failure stands, and runs without it", {
  run <- function(failed) {
    notes <- character()
    ran <- 0L
    testthat::local_mocked_bindings(
      showNotification = function(ui, action = NULL, duration = 5, closeButton = TRUE, id = NULL,
                                  type = c("default", "message", "warning", "error"), session = NULL) {
        notes <<- c(notes, paste(type[[1L]], ui))
        invisible(id)
      },
      removeNotification = function(id, session = NULL) invisible(id),
      .package = "shiny"
    )
    testthat::local_mocked_bindings(
      installWorkflowManagedStep = function(...) list(apply = function(...) stop("no managed step in process")),
      workflowSessionApplication = function(session) NULL,
      getDIAActiveManager = function() NULL,
      withDIAStateScope = function(manager, operation) operation(),
      runDIAReferenceDaAnalysis = function(settings, da_data, workflow_data, experiment_paths, contrasts, annotations, publish) {
        ran <<- ran + 1L
        list(contrasts = data.frame(friendly_names = "B_vs_A"), results = list(list(qvalue_warnings = NULL)))
      },
      .package = "MultiScholaR"
    )
    da_data <- shiny::reactiveValues(current_s4_object = list(entity_id = "in-process"))
    workflow_data <- shiny::reactiveValues(contrasts_tbl = data.frame(contrasts = "groupB-groupA"), uniprot_dat_cln = NULL,
      ruv_run_failed = failed)
    module <- function(id) shiny::moduleServer(id, function(input, output, session) {
      da_server_run_analysis_handler(input, output, session, session$ns, da_data, workflow_data, list())
      da_data
    })
    utils::capture.output(shiny::testServer(module, {
      session$setInputs(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0)
      session$setInputs(run_da_analysis = 1)
    }))
    list(ran = ran, notes = notes)
  }
  refused <- run(TRUE)
  expect_identical(refused$ran, 0L)
  expect_true(paste("error", k306Texts()$da) %in% refused$notes)
  guard <- run(FALSE)
  expect_identical(guard$ran, 1L)
})

# ---- 2. the ways out ----

test_that("KIT-306 T4: the explicit Skip RUV ends the failure and completes the tab as the correlation step left it", {
  bus <- k306Bus()
  k306Press(bus)
  expect_true(isTRUE(bus$ruv_run_failed))
  k306Press(bus, mode = "skip")
  expect_false(isTRUE(bus$ruv_run_failed))
  expect_identical(bus$tab_status$normalization, "complete")
  expect_identical(bus$tab_status$differential_expression, "pending")
})

test_that("KIT-306 T5: a later request that succeeds ends the failure", {
  bus <- k306Bus()
  k306Press(bus)
  expect_true(isTRUE(bus$ruv_run_failed))
  k306Press(bus, ran = function(...) invisible(NULL))
  expect_false(isTRUE(bus$ruv_run_failed))
  expect_identical(bus$tab_status$normalization, "complete")
  expect_identical(bus$tab_status$differential_expression, "pending")
})

test_that("KIT-306 T6 (guard): a request that succeeds first time changes nothing", {
  bus <- k306Bus()
  k306Press(bus, ran = function(...) invisible(NULL))
  expect_false(isTRUE(bus$ruv_run_failed))
  expect_identical(bus$tab_status, list(normalization = "complete", differential_expression = "pending"))
})

test_that("KIT-306 T7 (guard): a refusal before the request (correlation not done) and a failure after the result is in are not failures", {
  bus <- k306Bus()
  # KIT-345 (P02): a refusal with a RUV design selected is a failure (test-kit345); with the design none it is not.
  k306Press(bus, correlation = FALSE, choice = function(...) list(ruv_design = "none"))
  expect_false(isTRUE(bus$ruv_run_failed))
  expect_identical(bus$tab_status$normalization, "complete")
  k306Press(bus, ran = k306Commits, audit = function(...) stop("audit trail could not be written"))
  expect_false(isTRUE(bus$ruv_run_failed))
  expect_identical(bus$tab_status$normalization, "complete")
})

test_that("KIT-306 T8: a managed request that fails before its result is finished leaves the tab unfinished", {
  bus <- k306Bus()
  failed_with <- NULL
  runner <- list(run = function(actions, done = NULL, failed = NULL) failed(simpleError("boom: worker stopped")))
  dispatchProtNormRuvCovariates(runner, list(ruv_mode = "covariates"), bus, list2env(list()), list(), function(...) NULL,
    function() "group", finish = function(accepted) NULL, failed = function(e) failed_with <<- conditionMessage(e))
  expect_identical(failed_with, "boom: worker stopped")
  expect_true(isTRUE(bus$ruv_run_failed))
  expect_identical(bus$tab_status$normalization, "pending")
})

test_that("KIT-306 T9: Reset clears the failure", {
  norm_data <- new.env(parent = emptyenv())
  workflow_data <- new.env(parent = emptyenv())
  workflow_data$ruv_run_failed <- TRUE
  workflow_data$tab_status <- list(normalization = "pending", differential_expression = "disabled")
  resetProtNormReactiveState(normData = norm_data, workflowData = workflow_data)
  expect_false(isTRUE(workflow_data$ruv_run_failed))
})

# ---- 3. AUDIT-KIT-306 repairs: F01 (the head decides), F02 (exports), F03 (input refusals), F04 (the load's statuses) ----

test_that("KIT-306 T10 (F01, guard): a failure in the publication half after the RUV state is committed is not a failed request", {
  bus <- k306Bus()
  seen <- k306Press(bus, ran = function(settings, workflowData, normData) {
    k306Commits(settings, workflowData, normData)
    stop("the RUV covariates' files could not be copied into the project's staging folder")
  })
  expect_false(isTRUE(bus$ruv_run_failed))
  expect_identical(bus$tab_status$normalization, "complete")
  expect_false(grepl("not finished", seen$summary, fixed = TRUE))
})

test_that("KIT-306 T11 (F01, guard): a managed failure after the accepted commit is not a failed request", {
  bus <- k306Bus()
  failed_with <- NULL
  runner <- list(run = function(actions, done = NULL, failed = NULL) {
    state_manager <- bus$state_manager
    state_manager$current_state <- "ruv_covariates"
    bus$state_manager <- state_manager
    failed(simpleError("figures action stopped"))
  })
  dispatchProtNormRuvCovariates(runner, list(ruv_mode = "covariates"), bus, list2env(list()), list(), function(...) NULL,
    function() "group", finish = function(accepted) NULL, failed = function(e) failed_with <<- conditionMessage(e))
  expect_identical(failed_with, "figures action stopped")
  expect_false(isTRUE(bus$ruv_run_failed))
})

test_that("KIT-306 T12 (F01): an earlier failure is cleared by a delivered result whose combined figure then fails", {
  bus <- k306Bus()
  k306Press(bus)
  expect_true(isTRUE(bus$ruv_run_failed))
  k306Press(bus, ran = k306Commits, build = function(...) stop("the combined figure could not be drawn"))
  expect_false(isTRUE(bus$ruv_run_failed))
  expect_identical(bus$tab_status$normalization, "complete")
})

test_that("KIT-306 T13 (F03): the RUV design section's input refusals count as a failed request", {
  bus <- k306Bus()
  seen <- k306Press(bus, choice = function(...) rlang::abort("the typed k is missing", class = "omic_norm_ruv_design_invalid"))
  expect_true(isTRUE(bus$ruv_run_failed))
  expect_identical(bus$tab_status$normalization, "pending")
  expect_match(seen$summary, k306Texts()$stopped, fixed = TRUE)
})

test_that("KIT-306 T14 (F02): the normalisation tab's export refuses while the failure stands, and exports without it", {
  run <- function(failed) {
    exported <- 0L
    notes <- list()
    testthat::local_mocked_bindings(
      withDIAStateScope = function(manager, operation) operation(),
      getDIAActiveManager = function() NULL,
      assertProtNormExportHeadCurrent = function(...) invisible(NULL),
      getDIAOwnedInput = function(...) "filtered"
    )
    bus <- k306Bus()
    bus$ruv_run_failed <- failed
    k306Quiet(runProtNormExportObserver(list(), bus, list2env(list(correlation_filtering_complete = TRUE)), list(),
      canExportFilteredSessionFn = function(...) TRUE, resolveExportSourceDirFn = function(...) "dir",
      runExportSessionWorkflowFn = function(...) {
        exported <<- exported + 1L
        list(exportArtifacts = list(sessionFilename = "s.rds"))
      },
      showNotificationFn = function(message, type = "default", duration = 5, ...) notes[[length(notes) + 1L]] <<- list(message = message, type = type),
      messageFn = function(...) NULL))
    list(exported = exported, notes = notes)
  }
  refused <- run(TRUE)
  expect_identical(refused$exported, 0L)
  expect_identical(vapply(refused$notes, function(note) note$message, ""), paste0("The session cannot be exported yet: the RUV-III step did not run, so the RUV-III factors are not in the model. ",
    "Compute the RUV-III covariates again, or choose 'No removal of unwanted variation' at the top of the Normalization tab and press 'Compute RUV-III Covariates' to confirm, then export."))
  expect_identical(vapply(refused$notes, function(note) note$type, ""), "error")
  guard <- run(FALSE)
  expect_identical(guard$exported, 1L)
})

test_that("KIT-306 T15 (F02): a restored session clears the failure", {
  bus <- k306Bus()
  k306Press(bus)
  expect_true(isTRUE(bus$ruv_run_failed))
  testthat::local_mocked_bindings(
    withDIAStateScope = function(manager, operation) operation(),
    getDIAStateReference = function(...) NULL,
    diaStateHistory = function(manager) c("normalized", "correlation_filtered")
  )
  bus$state_manager <- list(workflow_type = "DIA_LIMPA", .context = list())
  k306Quiet(restoreProtNormTabState(NULL, bus, list2env(list())))
  expect_false(isTRUE(bus$ruv_run_failed))
})

# ---- 4. the Summary's saves (VAL-504; AUDIT-KIT-306 C1 to C3) ----

test_that("KIT-306 T16 (C1): the proteomics Summary's guard refuses while the failure stands, and passes without it", {
  summary_text <- paste0("The results cannot be saved yet: the RUV-III step did not run, so the RUV-III factors are not in the model. ",
    "Go back to the Normalization tab and compute the RUV-III covariates again, or choose 'No removal of unwanted variation' at the top of the Normalization tab and press 'Compute RUV-III Covariates' to confirm, then save.")
  bus <- k306Bus()
  expect_true(assertWorkflowSummaryHeadFinal(bus, "proteomics"))
  bus$ruv_run_failed <- TRUE
  error <- tryCatch(assertWorkflowSummaryHeadFinal(bus, "proteomics"), error = identity)
  expect_s3_class(error, "omic_norm_correlation_input_stale")
  expect_identical(if (inherits(error, "condition")) conditionMessage(error) else NA_character_, summary_text)
})

test_that("KIT-306 T17 (C1): a failed press, then the Summary's guard refuses; the explicit Skip lifts it", {
  bus <- k306Bus()
  k306Press(bus)
  expect_s3_class(tryCatch(assertWorkflowSummaryHeadFinal(bus, "proteomics"), error = identity), "omic_norm_correlation_input_stale")
  k306Press(bus, mode = "skip")
  expect_true(assertWorkflowSummaryHeadFinal(bus, "proteomics"))
})
