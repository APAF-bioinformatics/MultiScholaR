# KIT-305 (VAL-494, Q-metab-003): in the lipidomics and metabolomics normalisation tab, a run that asked for RUV and whose RUV
# step failed (legacy Manual with a k above the controls observed in every sample) is not a completed normalisation: the tab's
# completion flags are cleared, so the correlation filter's Skip and the export refuse. Hand-written, no stored values; the
# rows that fail on the earlier code fail BY VALUE. Texts are drafts for the owner's wording pass (VAL-41).

kit305Object <- function(class) kit172Object(kit172Values(305001L, missing = FALSE, n = 45L, n_itsd = 5L)$values, class)

#' An owner at the QC-complete state (the tab's start), as the tab's run finds it.
kit305Owner <- function(class, env = parent.frame()) {
  root <- withr::local_tempdir(.local_envir = env)
  fixture <- kit172Quiet(kit172Owner(root, kit305Object(class), class))
  withr::defer(closeDIAStateAdapter(fixture$owner), envir = env)
  prefix <- kit172Binding(class)$prefix
  kit172Quiet(commitWorkflowOmicsStoreStep(fixture$owner, paste0(prefix, "_qc_finalize"), paste0(prefix, "_qc_complete"),
    fixture$workflow$config_list, "QC complete"))
  fixture
}

kit305Runner <- function(manager) {
  list(progress = function(...) list(inc = function(...) invisible(NULL), close = function() invisible(NULL)),
    run = function(actions, done = function() NULL, failed = function(error) stop(error)) {
      outcome <- tryCatch({
        for (action in actions) {
          if (is.function(action$before)) action$before()
          if (is.null(action$context)) {
            action$deliver(list(display = list()))
          } else {
            step <- list(operation = action$operation, parameters = action$parameters, state_name = action$context$state_name,
              description = action$context$description)
            result <- runWorkflowOmicsReferenceStep(manager, step, action$context$config)
            action$deliver(list(stateReference = result$reference, value = result$value))
          }
        }
        NULL
      }, error = function(e) e)
      if (inherits(outcome, "error")) failed(outcome) else done()
    })
}

#' One tab run (route `in_process` or `managed`); `normData` may carry flags set before the run.
kit305Run <- function(fixture, class, route, ruv_mode, k, normData = new.env(parent = emptyenv())) {
  binding <- kit172Binding(class)
  binding$qc_plots <- function(...) invisible(NULL)
  log <- character()
  notes <- list()
  addLog <- function(entry) log <<- c(log, entry)
  testthat::local_mocked_bindings(showNotification = function(ui, action = NULL, duration = 5, closeButton = TRUE, id = NULL,
    type = "default", session = NULL) {
    notes[[length(notes) + 1L]] <<- list(type = type, message = paste(as.character(ui), collapse = " "))
    invisible(NULL)
  }, .package = "shiny")
  ruv <- utils::modifyList(kit172LegacyRuv(ruv_mode), list(manual_k = k, manual_percentage = 5))
  settings <- list(apply_itsd = FALSE, itsd_aggregation = "median", itsd_feature_ids = NULL, log_offset = 0,
    norm_method = "cyclicloess", ruv_mode = ruv_mode, ruv_parameters = ruv, grouping_variable = "group", shape_variable = "group",
    assay_names = NULL, qc_dir = NULL, experiment_paths = list())
  kit172Quiet(if (identical(route, "in_process")) {
    runWorkflowOmicsInProcessNormalisation(binding, fixture$owner, settings, normData, fixture$workflow$config_list, addLog,
      advance = function(detail) NULL, notify = function(...) shiny::showNotification(...), finish = function() NULL,
      itsd_table = NULL)
  } else {
    runWorkflowOmicsManagedNormalisation(binding, kit305Runner(fixture$owner), fixture$owner, settings, normData,
      fixture$workflow$config_list, addLog, finish = function() NULL, failed = function(error) addLog(paste("ERROR:", conditionMessage(error))))
  })
  list(log = log, notes = notes, normData = normData)
}

#' The tab's Skip of the correlation filter, as the handler runs it; the error it raises is returned.
kit305Skip <- function(fixture, class, normData) {
  testthat::local_mocked_bindings(showNotification = function(...) invisible(NULL), .package = "shiny")
  config <- omicGuiConfig(if (identical(class, "lipid")) "lipidomics" else "metabolomics")
  workflowData <- list(state_manager = fixture$owner, config_list = fixture$workflow$config_list, tab_status = list())
  tryCatch(kit172Quiet(skipOmicNormCorrelation(workflowData, normData, function(...) NULL, config)), error = function(e) e)
}

for (class in c("metab", "lipid")) for (route in c("in_process", "managed")) {
  test_that(paste("KIT-305 T1-T4:", class, route, "Manual k above the controls: the run is not complete and Skip refuses"), {
    skip_if_not(workflowOwnerCapable())
    fixture <- kit305Owner(class)
    prefix <- kit172Binding(class)$prefix
    run <- kit305Run(fixture, class, route, "manual", k = 8L)
    # The RUV step was attempted and refused for the stated cause (so a fixture that never reaches RUV cannot pass).
    expect_true(any(grepl("RUV-III cannot estimate 8 factors", run$log, fixed = TRUE)), info = paste(run$log, collapse = " | "))
    expect_identical(fixture$owner$current_state, paste0(prefix, "_normalized"))
    expect_false(isTRUE(run$normData$normalization_complete))
    expect_false(isTRUE(run$normData$ruv_complete))
    expect_true(any(grepl("The normalisation is not finished", run$log, fixed = TRUE)))
    skipped <- kit305Skip(fixture, class, run$normData)
    # The flag gate (`shiny::req`) is what refuses; any other error would be the harness, not the gate.
    expect_s3_class(skipped, "shiny.silent.error")
    expect_identical(fixture$owner$current_state, paste0(prefix, "_normalized"))
  })
}

test_that("KIT-305 T5 (guard): a Manual run within the controls completes and sets both flags", {
  skip_if_not(workflowOwnerCapable())
  for (class in c("metab", "lipid")) {
    fixture <- kit305Owner(class)
    run <- kit305Run(fixture, class, "in_process", "manual", k = 1L)
    expect_false(any(grepl("^ERROR", run$log)), info = paste(run$log, collapse = " | "))
    expect_true(isTRUE(run$normData$normalization_complete))
    expect_true(isTRUE(run$normData$ruv_complete))
  }
})

test_that("KIT-305 T6 (guard): a run that did not ask for RUV and fails keeps its flags as they were", {
  skip_if_not(workflowOwnerCapable())
  fixture <- kit305Owner("metab")
  testthat::local_mocked_bindings(runWorkflowOmicsReferenceBetweenSampleNormalisation = function(...) stop("kit305: refused"),
    .package = "MultiScholaR")
  normData <- new.env(parent = emptyenv())
  normData$normalization_complete <- TRUE
  run <- kit305Run(fixture, "metab", "in_process", "skip", k = 1L, normData = normData)
  expect_true(any(grepl("kit305: refused", run$log, fixed = TRUE)))
  expect_true(isTRUE(normData$normalization_complete))
  expect_false(any(grepl("The normalisation is not finished", run$log, fixed = TRUE)))
})
