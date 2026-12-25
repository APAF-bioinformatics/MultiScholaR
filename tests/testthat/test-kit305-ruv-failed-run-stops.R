# KIT-305 (VAL-494, Q-metab-003): in the lipidomics and metabolomics normalisation tab, a run that asked for RUV and whose RUV
# step failed before its result was delivered (legacy Manual with a k above the controls observed in every sample) is not a
# completed normalisation: the completion flags are cleared, the tab's normalisation status goes back to pending, the stop is
# shown, and Skip, Apply, the export and the DA refuse. Hand-written, no stored values; the rows that fail on the earlier code
# fail BY VALUE. Texts are drafts for the owner's wording pass (VAL-41).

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

#' The tab's flags as the tab initialises them (`omicNormReactiveState`), in an environment.
kit305Flags <- function() list2env(list(normalization_complete = FALSE, ruv_complete = FALSE, ruv_run_stopped = FALSE,
  correlation_filtering_complete = FALSE))

#' Record the notifications of the calling test: `notes$list` holds type, duration ("NULL" when none) and message.
kit305Notes <- function(env = parent.frame()) {
  notes <- new.env(parent = emptyenv())
  notes$list <- list()
  testthat::local_mocked_bindings(showNotification = function(ui, action = NULL, duration = 5, closeButton = TRUE, id = NULL,
    type = "default", session = NULL) {
    notes$list[[length(notes$list) + 1L]] <- list(type = type, duration = if (is.null(duration)) "NULL" else format(duration),
      message = paste(as.character(ui), collapse = " "))
    invisible(NULL)
  }, .package = "shiny", .env = env)
  notes
}

kit305Sentence <- "The normalisation is not finished"

#' The notifications of `notes` whose message holds `text`.
kit305Seen <- function(notes, text) Filter(function(n) grepl(text, n$message, fixed = TRUE), notes$list)

#' One tab run (route `in_process` or `managed`). `fail_figure` makes the RUV-corrected QC figure fail after the RUV result.
kit305Run <- function(fixture, class, route, ruv_mode, k, normData = kit305Flags(), fail_figure = FALSE) {
  binding <- kit172Binding(class)
  binding$qc_plots <- function(...) {
    if (isTRUE(fail_figure) && identical(list(...)$stage, "ruv_corrected")) stop("kit305: the RUV figure cannot be written")
    invisible(NULL)
  }
  out <- new.env(parent = emptyenv())
  out$log <- character()
  out$status <- "complete"
  addLog <- function(entry) out$log <- c(out$log, entry)
  on_stopped <- function() out$status <- "pending"
  ruv <- utils::modifyList(kit172LegacyRuv(ruv_mode), list(manual_k = k, manual_percentage = 5))
  settings <- list(apply_itsd = FALSE, itsd_aggregation = "median", itsd_feature_ids = NULL, log_offset = 0,
    norm_method = "cyclicloess", ruv_mode = ruv_mode, ruv_parameters = ruv, grouping_variable = "group", shape_variable = "group",
    assay_names = NULL, qc_dir = NULL, experiment_paths = list())
  # The cores' `on_stopped` argument is new with KIT-305; the earlier cores (the base tree) are called without it.
  stopped <- function(f) if ("on_stopped" %in% names(formals(f))) list(on_stopped = on_stopped) else list()
  kit172Quiet(if (identical(route, "in_process")) {
    do.call(runWorkflowOmicsInProcessNormalisation, c(list(binding, fixture$owner, settings, normData, fixture$workflow$config_list,
      addLog, advance = function(detail) NULL, notify = function(...) shiny::showNotification(...), finish = function() NULL,
      itsd_table = NULL), stopped(runWorkflowOmicsInProcessNormalisation)))
  } else {
    do.call(runWorkflowOmicsManagedNormalisation, c(list(binding, kit305Runner(fixture$owner), fixture$owner, settings, normData,
      fixture$workflow$config_list, addLog, finish = function() NULL,
      failed = function(error) addLog(paste("ERROR:", conditionMessage(error)))), stopped(runWorkflowOmicsManagedNormalisation)))
  })
  list(log = out$log, status = out$status, normData = normData)
}

kit305Config <- function(class) omicGuiConfig(if (identical(class, "lipid")) "lipidomics" else "metabolomics")
kit305WorkflowData <- function(fixture) list(state_manager = fixture$owner, config_list = fixture$workflow$config_list, tab_status = list())

#' The tab's Skip of the correlation filter; the condition it raises (or its value) is returned.
kit305Skip <- function(fixture, class, normData)
  tryCatch(kit172Quiet(skipOmicNormCorrelation(kit305WorkflowData(fixture), normData, function(...) NULL, kit305Config(class))),
    error = function(e) e)

#' The tab's Apply of the correlation filter.
kit305Apply <- function(fixture, class, normData)
  tryCatch(kit172Quiet(applyOmicNormCorrelation(list(min_pearson_correlation_threshold = 0.5), kit305WorkflowData(fixture), normData,
    function(...) NULL, kit305Config(class))), error = function(e) e)

#' The tab's export of the normalised session.
kit305Export <- function(fixture, class, normData)
  kit172Quiet(exportOmicNormSession(list(), kit305WorkflowData(fixture), fixture$paths, "kit305", normData, function(...) NULL,
    kit305Config(class)))

for (class in c("metab", "lipid")) for (route in c("in_process", "managed")) {
  test_that(paste("KIT-305 T1-T4:", class, route, "Manual k above the controls: the run stops, the tab says so, Skip, Apply and export refuse"), {
    skip_if_not(workflowOwnerCapable())
    notes <- kit305Notes()
    fixture <- kit305Owner(class)
    prefix <- kit172Binding(class)$prefix
    run <- kit305Run(fixture, class, route, "manual", k = 8L)
    # The RUV step was attempted and refused for the stated cause (so a fixture that never reaches RUV cannot pass).
    expect_true(any(grepl("RUV-III cannot estimate 8 factors", run$log, fixed = TRUE)), info = paste(run$log, collapse = " | "))
    expect_identical(fixture$owner$current_state, paste0(prefix, "_normalized"))
    expect_false(isTRUE(run$normData$normalization_complete))
    expect_false(isTRUE(run$normData$ruv_complete))
    expect_identical(run$status, "pending")
    # The sentence: once in the log after the error line, once as a notification that stays (no duration).
    at_error <- grep("^ERROR", run$log)
    at_sentence <- grep(kit305Sentence, run$log, fixed = TRUE)
    expect_length(at_sentence, 1L)
    expect_true(length(at_error) >= 1L && length(at_sentence) == 1L && min(at_error) < at_sentence)
    seen <- kit305Seen(notes, kit305Sentence)
    expect_length(seen, 1L)
    expect_identical(vapply(seen, function(n) n$duration, ""), "NULL")
    expect_identical(vapply(seen, function(n) n$type, ""), "error")
    expect_true(all(grepl("larger set of control features", vapply(seen, function(n) n$message, ""), fixed = TRUE)) && length(seen) == 1L)
    # The refusals, each with its reason.
    skipped <- kit305Skip(fixture, class, run$normData)
    expect_s3_class(skipped, "shiny.silent.error")
    applied <- kit305Apply(fixture, class, run$normData)
    expect_s3_class(applied, "shiny.silent.error")
    expect_length(kit305Seen(notes, "stopped before the correction for unwanted variation was applied"), 2L)
    expect_false(isTRUE(kit305Export(fixture, class, run$normData)))
    expect_length(kit305Seen(notes, "complete normalization before exporting"), 1L)
    expect_identical(fixture$owner$current_state, paste0(prefix, "_normalized"))
  })
}

test_that("KIT-305 T5 (guard): a Manual run within the controls completes and sets both flags, in process and managed", {
  skip_if_not(workflowOwnerCapable())
  notes <- kit305Notes()
  for (class in c("metab", "lipid")) for (route in c("in_process", "managed")) {
    fixture <- kit305Owner(class)
    run <- kit305Run(fixture, class, route, "manual", k = 1L)
    expect_false(any(grepl("^ERROR", run$log)), info = paste(class, route, paste(run$log, collapse = " | ")))
    expect_true(isTRUE(run$normData$normalization_complete), info = paste(class, route))
    expect_true(isTRUE(run$normData$ruv_complete), info = paste(class, route))
    expect_identical(run$status, "complete")
  }
  expect_length(kit305Seen(notes, kit305Sentence), 0L)
})

test_that("KIT-305 T6 (guard): a run that did not ask for RUV and fails keeps its flags as they were", {
  skip_if_not(workflowOwnerCapable())
  notes <- kit305Notes()
  fixture <- kit305Owner("metab")
  testthat::local_mocked_bindings(runWorkflowOmicsReferenceBetweenSampleNormalisation = function(...) stop("kit305: refused"),
    .package = "MultiScholaR")
  normData <- kit305Flags()
  normData$normalization_complete <- TRUE
  run <- kit305Run(fixture, "metab", "in_process", "skip", k = 1L, normData = normData)
  expect_true(any(grepl("kit305: refused", run$log, fixed = TRUE)))
  expect_true(isTRUE(normData$normalization_complete))
  expect_identical(run$status, "complete")
  expect_length(kit305Seen(notes, kit305Sentence), 0L)
})

test_that("KIT-305 T6b: a run that asked for RUV and fails before RUV is stopped, and the controls advice is not given", {
  skip_if_not(workflowOwnerCapable())
  notes <- kit305Notes()
  fixture <- kit305Owner("metab")
  testthat::local_mocked_bindings(runWorkflowOmicsReferenceLog2 = function(...) stop("kit305: log2 refused"),
    .package = "MultiScholaR")
  run <- kit305Run(fixture, "metab", "in_process", "manual", k = 1L)
  expect_true(any(grepl("kit305: log2 refused", run$log, fixed = TRUE)))
  expect_false(isTRUE(run$normData$normalization_complete))
  expect_identical(run$status, "pending")
  seen <- kit305Seen(notes, kit305Sentence)
  expect_length(seen, 1L)
  expect_false(any(grepl("control features", vapply(seen, function(n) n$message, ""), fixed = TRUE)))
})

test_that("KIT-305 T7 (guard): RUV succeeds and its figure fails: the flags stay, the head is the corrected state, nothing is called a stop", {
  skip_if_not(workflowOwnerCapable())
  notes <- kit305Notes()
  for (class in c("metab", "lipid")) {
    fixture <- kit305Owner(class)
    run <- kit305Run(fixture, class, "in_process", "manual", k = 1L, fail_figure = TRUE)
    expect_true(any(grepl("kit305: the RUV figure cannot be written", run$log, fixed = TRUE)), info = class)
    expect_true(isTRUE(run$normData$normalization_complete), info = class)
    expect_true(isTRUE(run$normData$ruv_complete), info = class)
    expect_identical(run$status, "complete", info = class)
    expect_identical(fixture$owner$current_state, paste0(kit172Binding(class)$prefix, "_ruv_corrected"), info = class)
  }
  expect_length(kit305Seen(notes, kit305Sentence), 0L)
})

test_that("KIT-305 T7b: the design 'none' and a delivered RUV result are not RUV stops", {
  omicsRuvRunStopped <- get0("omicsRuvRunStopped", envir = asNamespace("MultiScholaR"), ifnotfound = NULL)
  skip_if(is.null(omicsRuvRunStopped), "the function is new with KIT-305")
  logged <- character()
  for (case in list(list(mode = "none", delivered = FALSE), list(mode = "manual", delivered = TRUE), list(mode = "skip", delivered = FALSE))) {
    normData <- kit305Flags()
    normData$normalization_complete <- TRUE
    stopped <- omicsRuvRunStopped(normData, list(ruv_mode = case$mode), function(text) logged <<- c(logged, text),
      simpleError("kit305"), case$delivered, function(text) stop("must not notify"))
    expect_false(stopped)
    expect_true(normData$normalization_complete)
  }
  expect_length(logged, 0L)
})

#' The tab's observers for the journey rows: the run, Skip, and the DA's own run button with its gate.
kit305JourneyServer <- function(fixture, omic, probe) {
  force(fixture); force(omic); force(probe)
  function(input, output, session) {
    workflow <- fixture$workflow
    addLog <- function(entry) probe$log <- c(probe$log, entry)
    aesthetics <- function(...) list(color_var = "group", shape_var = NULL)
    daData <- list2env(list(current_state_name = NULL, analysis_complete = FALSE))
    normData <- omicNormReactiveState()
    session$userData$probe_norm <- normData
    config <- omicGuiConfig(omic)
    binding <- if (identical(omic, "lipidomics")) lipidomicsDeclarationBinding else metabolomicsDeclarationBinding
    shiny::observeEvent(input$run_normalization, runOmicNormPipeline(input, workflow, fixture$paths, normData, addLog, aesthetics, config))
    shiny::observeEvent(input$skip_correlation_filter, skipOmicNormCorrelation(workflow, normData, addLog, config))
    shiny::observeEvent(input$run_da_analysis, {
      # As the application: no session was loaded, so the DA falls back to the head, which the tab's status gates.
      runOmicDaAnalysis(input, session, workflow, daData, fixture$paths, config$da, binding)
    })
  }
}

for (omic in c("lipidomics", "metabolomics")) {
  test_that(paste("KIT-305 T8:", omic, "Skip RUV, Skip correlation, then a failed Manual run: the DA is refused"), {
    skip_if_not(workflowOwnerCapable())
    notes <- kit305Notes()
    class <- if (identical(omic, "lipidomics")) "lipid" else "metab"
    fixture <- kit305Owner(class)
    prefix <- kit172Binding(class)$prefix
    probe <- new.env()
    seen <- new.env()
    kit172Quiet(utils::capture.output(shiny::testServer(kit305JourneyServer(fixture, omic, probe), {
      inputs <- omicsTabInputs()
      inputs$apply_itsd <- FALSE
      inputs$ruv_mode <- "skip"
      do.call(session$setInputs, inputs)
      session$setInputs(run_normalization = 1)
      session$flushReact()
      session$setInputs(skip_correlation_filter = 1)
      session$flushReact()
      seen$after_skip <- fixture$workflow$tab_status$normalization
      session$setInputs(ruv_mode = "manual", ruv_k = 30L, ruv_percentage = 20)
      session$setInputs(run_normalization = 2)
      session$flushReact()
      seen$flags <- shiny::isolate(c(normalization_complete = session$userData$probe_norm$normalization_complete,
        ruv_complete = session$userData$probe_norm$ruv_complete))
      seen$status <- fixture$workflow$tab_status$normalization
      seen$head <- fixture$owner$current_state
      session$setInputs(da_q_val_thresh = 0.05, treat_lfc_cutoff = 0, formula_string = "~ 0 + group")
      session$setInputs(run_da_analysis = 1)
      session$flushReact()
    })))
    expect_identical(seen$after_skip, "complete")
    # The second run was attempted and failed in its RUV step.
    expect_true(any(grepl("Running RUV-III (mode: manual", probe$log, fixed = TRUE)), info = paste(probe$log, collapse = " | "))
    expect_true(any(grepl("^ERROR", probe$log)), info = paste(probe$log, collapse = " | "))
    expect_identical(seen$head, paste0(prefix, "_normalized"))
    expect_identical(unname(seen$flags), c(FALSE, FALSE))
    expect_identical(seen$status, "pending")
    # the head is the normalisation's own result, so the press names the unfinished Normalization tab, as the status does
    unfinished <- omicGuiConfig(omic)$da$texts[["status_waiting"]]
    expect_length(kit305Seen(notes, unfinished), 1L)
  })
}

# The managed tab's own failure path (R/mod_omic_norm.R): the RUV action ends before it delivers (as KIT-252 G3's chain);
# the stop sentence is shown once, the status is pending, and the earlier success is not kept.
test_that("KIT-305 T9: the managed lipidomics tab, RUV action stopped: one sentence, the status pending, the flags cleared", {
  skip_if_not(workflowOwnerCapable())
  root <- withr::local_tempdir()
  fixture <- lipidDeclarationsOwner(file.path(root, "lipid"))
  withr::defer(closeDIAStateAdapter(fixture$owner))
  fixture$workflow$tab_status$normalization <- "complete"
  binding <- omicsDeclarationBindings()[["lipidomics"]]
  ruv <- paste0(binding$prefix, "_ruv")
  probe <- new.env()
  log <- new.env(parent = emptyenv())
  protNormW3Notices(log, root)
  omicsManagedChainMocks(fixture, probe)
  chain_run <- get("runWorkflowAction", envir = asNamespace("MultiScholaR"))
  testthat::local_mocked_bindings(
    runWorkflowAction = function(operation, ...) {
      probe$last <- operation
      if (identical(operation, ruv)) return(paste0("worker-", operation))
      chain_run(operation, ...)
    },
    pollWorkflowAction = function(owner) list(status = if (identical(probe$last, ruv)) "memory_guard" else "complete", error = NULL),
    .package = "MultiScholaR")
  assays <- names(methods::slot(fixture$object, binding$data_slot))
  id_column <- methods::slot(fixture$object, binding$id_slot)
  ids <- stats::setNames(lapply(assays, function(assay) methods::slot(fixture$object, binding$data_slot)[[assay]][[id_column]]), assays)
  seen <- new.env()
  suppressWarnings(suppressMessages(utils::capture.output(shiny::testServer(omicsTabServer(fixture, "lipidomics", probe, TRUE), {
    do.call(session$setInputs, omicsTabInputs())
    session$setInputs(`intensity-intensity_cutoff_percentile` = 1, `intensity-proportion_below_cutoff` = 0.5, `intensity-apply_filter` = 1)
    session$flushReact()
    session$setInputs(`duplicates-resolve_duplicates` = 1)
    session$flushReact()
    commitWorkflowOmicsStoreStep(fixture$owner, "lipid_qc_finalize", "lipid_qc_complete", list(), "QC processing complete - ready for normalization")
    norm <- session$userData$probe_norm
    norm$itsd_selections <- stats::setNames(lapply(assays, function(assay) 1:2), assays)
    norm$itsd_candidate_ids <- ids
    norm$assay_names <- assays
    session$setInputs(run_normalization = 1)
    session$flushReact()
    seen$flags <- shiny::isolate(c(normalization_complete = norm$normalization_complete, ruv_complete = norm$ruv_complete))
  }))))
  sentence <- grep(kit305Sentence, log$notes, fixed = TRUE, value = TRUE)
  expect_length(sentence, 1L)
  expect_true(startsWith(sentence, "[error NULL]"))
  expect_false(grepl("control features", sentence, fixed = TRUE))
  # The refusal is shown by the step once; the tab adds no second "Error:" notice.
  expect_length(grep("^\\[error 15\\]", log$notes), 1L)
  expect_length(grep("^\\[error 5\\] Error:", log$notes), 0L)
  expect_identical(unname(seen$flags), c(FALSE, FALSE))
  expect_identical(fixture$workflow$tab_status$normalization, "pending")
})

# KIT-305 (VAL-497): the Summary's three saves refuse after a stopped run, and allow again after a successful run.
kit305SummaryText <- "asked for a correction for unwanted variation (RUV) that could not be applied"

#' What the Summary's guard and its three saves say now: the guard's condition (or TRUE), and each save's notices.
kit305SummaryProbe <- function(fixture, omic, dir) {
  wd <- fixture$workflow
  config <- omicGuiConfig(omic)$summary
  dirs <- stats::setNames(list(list(base_dir = dir, source_dir = dir)), omic)
  record <- function() {
    messages <- character()
    list(notify = function(message, type = "message", duration = 5) messages <<- c(messages, as.character(message)),
      get = function() messages)
  }
  save <- record(); report <- record(); export <- record()
  kit172Quiet(utils::capture.output({
    guard <- tryCatch(assertWorkflowSummaryHeadFinal(wd, omic), error = function(e) e)
    tryCatch(saveWorkflowSummaryParameters(config, wd, dirs, omic, "kit305", "d", save$notify, done = function(...) NULL,
      failed = function(...) NULL, catFn = function(...) NULL), error = function(e) NULL)
    tryCatch(renderWorkflowSummaryReport(config, wd, dirs, omic, "kit305", report$notify, progress = function(...) NULL), error = function(e) NULL)
    tryCatch(writeWorkflowSummarySessionState(config, wd, dirs, omic, "kit305", "d", list(), export$notify), error = function(e) NULL)
  }))
  list(guard = guard, save = save$get(), report = report$get(), export = export$get())
}

kit305Refused <- function(probe) {
  c(guard = inherits(probe$guard, "omic_norm_correlation_input_stale") && grepl(kit305SummaryText, conditionMessage(probe$guard), fixed = TRUE),
    save = any(grepl(kit305SummaryText, probe$save, fixed = TRUE)), report = any(grepl(kit305SummaryText, probe$report, fixed = TRUE)),
    export = any(grepl(kit305SummaryText, probe$export, fixed = TRUE)))
}

for (omic in c("lipidomics", "metabolomics")) {
  test_that(paste("KIT-305 T10:", omic, "the Summary's Save, report and export are refused after a failed Manual run, and allowed after a successful run or Skip"), {
    skip_if_not(workflowOwnerCapable())
    notes <- kit305Notes()
    class <- if (identical(omic, "lipidomics")) "lipid" else "metab"
    fixture <- kit305Owner(class)
    dir <- withr::local_tempdir()
    probe <- new.env()
    seen <- new.env()
    press <- function(session, n, mode, k) {
      session$setInputs(ruv_mode = mode, ruv_k = k, ruv_percentage = 20)
      session$setInputs(run_normalization = n)
      session$flushReact()
    }
    kit172Quiet(utils::capture.output(shiny::testServer(kit305JourneyServer(fixture, omic, probe), {
      inputs <- omicsTabInputs()
      inputs$apply_itsd <- FALSE
      do.call(session$setInputs, inputs)
      press(session, 1L, "skip", 1L)
      seen$skip_first <- kit305SummaryProbe(fixture, omic, dir)
      press(session, 2L, "manual", 30L)
      seen$failed <- kit305SummaryProbe(fixture, omic, dir)
      seen$failed_marker <- fixture$workflow$ruv_run_failed
      press(session, 3L, "manual", 1L)
      seen$success <- kit305SummaryProbe(fixture, omic, dir)
      press(session, 4L, "manual", 30L)
      seen$failed_again <- kit305SummaryProbe(fixture, omic, dir)
      press(session, 5L, "skip", 1L)
      seen$skip_again <- kit305SummaryProbe(fixture, omic, dir)
    })))
    expect_true(any(grepl("^ERROR", probe$log)), info = paste(probe$log, collapse = " | "))
    expect_true(isTRUE(seen$failed_marker))
    for (case in c("failed", "failed_again")) expect_identical(unname(kit305Refused(seen[[case]])), rep(TRUE, 4L), info = case)
    for (case in c("skip_first", "success", "skip_again")) expect_identical(unname(kit305Refused(seen[[case]])), rep(FALSE, 4L), info = case)
    # A successful run (here the last, Skip RUV) clears the marker.
    expect_false(isTRUE(fixture$workflow$ruv_run_failed))
  })
}

# Audit R1-03: a failed run, then a run whose RUV result is delivered but whose RUV figure fails. The corrected head is current
# and the Summary's marker of the earlier stop is stale: the Summary must allow.
for (omic in c("lipidomics", "metabolomics")) {
  test_that(paste("KIT-305 T11:", omic, "a stop, then a run whose RUV is delivered and whose figure fails: the Summary allows"), {
    skip_if_not(workflowOwnerCapable())
    notes <- kit305Notes()
    class <- if (identical(omic, "lipidomics")) "lipid" else "metab"
    fixture <- kit305Owner(class)
    dir <- withr::local_tempdir()
    probe <- new.env()
    seen <- new.env()
    figure <- new.env()
    figure$fail <- FALSE
    drawn <- function(...) {
      if (isTRUE(figure$fail) && identical(list(...)$stage, "ruv_corrected")) stop("kit305: the RUV figure cannot be written")
      invisible(NULL)
    }
    testthat::local_mocked_bindings(generateLipidQcPlots = drawn, generateMetabQcPlots = drawn, .package = "MultiScholaR")
    press <- function(session, n, mode, k) {
      session$setInputs(ruv_mode = mode, ruv_k = k, ruv_percentage = 20)
      session$setInputs(run_normalization = n)
      session$flushReact()
    }
    kit172Quiet(utils::capture.output(shiny::testServer(kit305JourneyServer(fixture, omic, probe), {
      inputs <- omicsTabInputs()
      inputs$apply_itsd <- FALSE
      do.call(session$setInputs, inputs)
      press(session, 1L, "skip", 1L)
      press(session, 2L, "manual", 30L)
      seen$stopped <- kit305SummaryProbe(fixture, omic, dir)
      seen$marker_stopped <- fixture$workflow$ruv_run_failed
      figure$fail <- TRUE
      press(session, 3L, "manual", 1L)
      seen$flags <- shiny::isolate(c(normalization_complete = session$userData$probe_norm$normalization_complete,
        ruv_complete = session$userData$probe_norm$ruv_complete))
      seen$after <- kit305SummaryProbe(fixture, omic, dir)
      seen$marker_after <- fixture$workflow$ruv_run_failed
      seen$head <- fixture$owner$current_state
    })))
    expect_true(isTRUE(seen$marker_stopped))
    expect_identical(unname(kit305Refused(seen$stopped)), rep(TRUE, 4L))
    expect_true(any(grepl("kit305: the RUV figure cannot be written", probe$log, fixed = TRUE)), info = paste(probe$log, collapse = " | "))
    expect_identical(seen$head, paste0(kit172Binding(class)$prefix, "_ruv_corrected"))
    expect_identical(unname(seen$flags), c(TRUE, TRUE))
    expect_false(isTRUE(seen$marker_after))
    expect_identical(unname(kit305Refused(seen$after)), rep(FALSE, 4L))
  })
}
