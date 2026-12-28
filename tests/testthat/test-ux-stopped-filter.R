# A correlation filter or Skip that stops after the table has moved leaves no earlier filter for the next step to use
# (fault-injection audit of 27 December 2026).

# A project driven through the Normalization tab. `steps(press, seen)` presses the buttons; `press(button, ...)`
# answers them. `seen$break_figures()` makes the filter's or the covariates' figures fail until `seen$mend()`.
usfDrive <- function(steps, make = protNormW1LimpaOwner, type = NULL, managed = TRUE, env = parent.frame()) {
  fixture <- make(env)
  if (!is.null(type)) fixture$manager$setWorkflowType(type)
  probe <- new.env()
  log <- new.env(parent = emptyenv())
  protNormW3Notices(log, fixture$root, env = env)
  if (managed) protNormW3Managed(fixture, probe, env = env)
  click <- protNormW3Clicker()
  seen <- new.env(parent = emptyenv())
  broken <- new.env(parent = emptyenv())
  broken$on <- FALSE
  stopWhenBroken <- function() if (broken$on) stop("usf boom")
  if (managed) {
    dispatch <- get("runWorkflowAction", asNamespace("MultiScholaR"))
    testthat::local_mocked_bindings(runWorkflowAction = function(operation, input_references, parameters, ...) {
      if (grepl("qc-figures", operation) && !identical(parameters$figures, "composite")) stopWhenBroken()
      dispatch(operation, input_references, parameters, ...)
    }, .package = "MultiScholaR", .env = env)
  } else {
    draw <- get("publishDIAActionOutputs", asNamespace("MultiScholaR"))
    testthat::local_mocked_bindings(publishDIAActionOutputs = function(...) {
      stopWhenBroken()
      draw(...)
    }, .package = "MultiScholaR", .env = env)
  }
  seen$break_figures <- function() broken$on <- TRUE
  seen$mend <- function() broken$on <- FALSE
  seen$log <- log
  seen$fixture <- fixture
  protNormCoreQuiet(utils::capture.output(shiny::testServer(mod_prot_norm_server, args = list(
    workflow_data = fixture$workflow, experiment_paths = fixture$paths, omic_type = "proteomics", experiment_label = "core"), {
    press <- function(button, ...) {
      click(button, ...)(session)
      session$flushReact()
      for (i in seq_len(40L)) session$elapse(100)
    }
    do.call(session$setInputs, protNormW3Inputs("covariates"))
    seen$correlation_text <- function() paste(output$correlation_filter_summary, collapse = "\n")
    seen$ruv_text <- function() paste(output$ruv_covariates_summary, collapse = "\n")
    seen$removed_text <- function() paste(output$correlation_removed_samples$html, collapse = "\n")
    steps(press, seen)
  })))
  c(as.list(seen), fixture)
}

usfState <- function(fixture) withDIAStateScope(fixture$manager, function() fixture$manager$getState())

# A threshold that drops some samples and keeps the others.
usfThreshold <- function(fixture) {
  pairs <- protNormCoreQuiet(pearsonCorForSamplePairs(usfState(fixture), tech_rep_remove_regex = "pool",
    correlation_group = "group"))
  names <- unlist(pairs[, vapply(pairs, function(x) is.character(x) || is.factor(x), logical(1))][1:2])
  best <- sort(unique(tapply(rep(pairs$pearson_correlation, 2L), as.character(names), max)))
  mean(best[1:2])
}

# What the export says: the session is written only for a filter the tab has taken.
usfExport <- function(fixture) tryCatch({
  protNormCoreQuiet(shiny::isolate(fixture$workflow$export_session_for_copy()))
  "exported"
}, error = function(error) conditionMessage(error))

usfSamples <- function(object) length(setdiff(colnames(object@protein_quant_table), object@protein_id_column))

for (managed in c(TRUE, FALSE)) local({
  managed <- managed
  route <- if (managed) "on the worker" else "in process"
  test_that(paste("after a stricter filter stops, Compute RUV-III refuses and a redo equals a new project,", route), {
    skip_if_not(workflowOwnerCapable())
    threshold <- NULL
    # In its own frame, so that the worker's stand-ins of this project are gone before the new one is made.
    stopped <- local(usfDrive(env = environment(), managed = managed, steps = function(press, seen) {
      press("run_normalization")
      press("apply_correlation_filter")
      press("apply_ruv_covariates")
      seen$first <- usfState(list(manager = seen$fixture$manager))
      threshold <<- usfThreshold(list(manager = seen$fixture$manager))
      seen$break_figures()
      press("apply_correlation_filter", min_pearson_correlation_threshold = threshold)
      seen$mend()
      seen$export <- usfExport(seen$fixture)
      seen$status <- shiny::isolate(seen$fixture$workflow$tab_status)
      seen$count <- length(seen$log$notes)
      press("apply_ruv_covariates")
      seen$head <- seen$fixture$manager$current_state
      seen$refusal <- paste(utils::tail(seen$log$notes, -seen$count), collapse = " | ")
      press("apply_correlation_filter")
      press("apply_ruv_covariates")
      seen$redone <- usfState(list(manager = seen$fixture$manager))
    }))
    expect_match(stopped$export, "Apply Correlation Filter")
    expect_identical(stopped$status$normalization, "pending")
    expect_identical(stopped$head, "correlation_filtered")
    expect_match(stopped$refusal, "apply or skip the correlation filter first")
    expect_lt(usfSamples(stopped$redone), usfSamples(stopped$first))

    fresh <- usfDrive(managed = managed, steps = function(press, seen) {
      press("run_normalization")
      press("apply_correlation_filter", min_pearson_correlation_threshold = threshold)
      press("apply_ruv_covariates")
      seen$final <- usfState(list(manager = seen$fixture$manager))
    })
    expect_equal(as.data.frame(stopped$redone@protein_quant_table), as.data.frame(fresh$final@protein_quant_table))
    expect_equal(as.data.frame(stopped$redone@design_matrix), as.data.frame(fresh$final@design_matrix))
  })
})

for (type in c("DIA", "LFQ", "TMT")) local({
  type <- type
  test_that(paste(type, "a Skip that stops after the table moved leaves the export refused"), {
    skip_if_not(workflowOwnerCapable())
    result <- usfDrive(make = protNormCoreOwner, type = type, managed = FALSE, steps = function(press, seen) {
      do.call(press, list("run_normalization", ruv_mode = "skip"))
      press("apply_correlation_filter", min_pearson_correlation_threshold = usfThreshold(list(manager = seen$fixture$manager)))
      seen$filtered <- usfSamples(usfState(list(manager = seen$fixture$manager)))
      seen$break_figures()
      press("skip_correlation_filter")
      seen$mend()
      seen$export <- usfExport(seen$fixture)
      seen$status <- shiny::isolate(seen$fixture$workflow$tab_status)
      seen$after <- usfSamples(usfState(list(manager = seen$fixture$manager)))
      press("skip_correlation_filter")
      seen$redone <- usfExport(seen$fixture)
    })
    expect_gt(result$after, result$filtered)
    expect_match(result$export, "Apply Correlation Filter")
    expect_identical(result$status$normalization, "pending")
    expect_identical(result$redone, "exported")
  })
})

test_that("study_parameters.txt states the RUV run the analysed table holds, not an earlier one", {
  skip_if_not(workflowOwnerCapable())
  result <- usfDrive(steps = function(press, seen) {
    press("run_normalization")
    press("apply_correlation_filter")
    press("apply_ruv_covariates")
    seen$break_figures()
    press("apply_ruv_covariates", ruv_k = 2)
    seen$mend()
  })
  table <- withDIAStateScope(result$manager, function() getDIAStateReference(result$manager))
  k <- withDIAStateScope(result$manager, function() readDIAStateMetadata(result$manager, table))$config$ruv_k
  expect_identical(as.integer(k), 2L)
  write <- function() {
    utils::capture.output(createWorkflowArgsFromConfig("usf", source_dir_path = result$paths$source_dir,
      final_s4_object = table, workflow_data = result$workflow, omic_type = "proteomics"))
    readLines(file.path(result$paths$source_dir, "study_parameters.txt"), warn = FALSE)
  }
  lines <- write()
  expect_false(any(grepl("Best k value: 1$", lines)))
  expect_true(any(grepl("Best k value: 2$", lines)))
  # A first run or a loaded project holds no result on the bus.
  result$workflow$ruv_optimization_result <- NULL
  expect_true(any(grepl("Best k value: 2$", write())))
})

usfStoppedText <- "The correlation filter did not finish. Apply or skip it again."

for (managed in c(TRUE, FALSE)) local({
  managed <- managed
  route <- if (managed) "on the worker" else "in process"
  test_that(paste("after a stopped Apply or Skip the summaries no longer describe the earlier filter,", route), {
    skip_if_not(workflowOwnerCapable())
    result <- usfDrive(managed = managed, steps = function(press, seen) {
      press("run_normalization")
      press("apply_correlation_filter")
      press("apply_ruv_covariates")
      seen$break_figures()
      press("apply_correlation_filter", min_pearson_correlation_threshold = usfThreshold(list(manager = seen$fixture$manager)))
      seen$apply <- c(seen$correlation_text(), seen$ruv_text())
      # A Skip runs in the app's own process on both routes; only the in-process set-up can stop it.
      if (!managed) {
        seen$mend()
        press("apply_correlation_filter")
        press("apply_ruv_covariates")
        seen$break_figures()
        press("skip_correlation_filter")
        seen$skip <- c(seen$correlation_text(), seen$ruv_text())
      }
    })
    expect_identical(result$apply, c(usfStoppedText, ""))
    if (!managed) expect_identical(result$skip, c(usfStoppedText, ""))
  })
})

test_that("the not-finished sentence of a refused RUV-III press goes once the covariates are computed", {
  skip_if_not(workflowOwnerCapable())
  result <- usfDrive(steps = function(press, seen) {
    press("run_normalization")
    press("apply_correlation_filter")
    seen$break_figures()
    press("apply_correlation_filter", min_pearson_correlation_threshold = usfThreshold(list(manager = seen$fixture$manager)))
    seen$mend()
    press("apply_ruv_covariates")
    press("apply_correlation_filter")
    seen$before <- seen$correlation_text()
    press("apply_ruv_covariates")
    seen$after <- seen$correlation_text()
  })
  expect_match(result$before, "the RUV-III step did not run")
  expect_no_match(result$after, "did not run|is not finished|Next: press")
  expect_match(result$after, "Samples remaining: [0-9]+")
  expect_match(result$after, "Ready for differential expression analysis.", fixed = TRUE)
})

for (type in c("DIA", "LFQ")) local({
  type <- type
  test_that(paste(type, "a differential analysis after a stopped Skip says which step and button"), {
    skip_if_not(workflowOwnerCapable())
    result <- usfDrive(make = protNormCoreOwner, type = type, managed = FALSE, steps = function(press, seen) {
      do.call(press, list("run_normalization", ruv_mode = "skip"))
      press("apply_correlation_filter")
      testthat::local_mocked_bindings(updateProteinFiltering = function(...) stop("usf boom"), .package = "MultiScholaR")
      press("skip_correlation_filter")
      seen$refusal <- tryCatch({
        assertWorkflowExportReady(seen$fixture$manager)
        "allowed"
      }, saved_entity_outputs_pending = function(error) conditionMessage(error))
    })
    expect_match(result$refusal, "Apply or skip the correlation filter again on the Normalization tab", fixed = TRUE)
  })
})

# The window's own project loaded over the tab, as "Load session" does; the bus signals the tab by an active binding.
usfSignal <- function(make) function(envir) {
  fixture <- make(envir)
  signal <- shiny::reactiveVal(NULL)
  makeActiveBinding("native_session_restored", function(value) if (missing(value)) signal() else signal(value),
    fixture$workflow)
  fixture
}

usfArchive <- function(fixture) {
  protNormCoreQuiet(shiny::isolate(fixture$workflow$export_session_for_copy()))
  source_dir <- fixture$manager$.context$experiment_paths$source_dir
  file.path(source_dir, jsonlite::read_json(file.path(source_dir, "filtered_session_latest.json"))$archive)
}

usfLoad <- function(fixture, archive, replace = TRUE) {
  paths <- fixture$workflow$state_manager$.context$experiment_paths
  session <- shiny::getDefaultReactiveDomain()
  imported <- protNormCoreQuiet(openDIANativeSession(archive, paths$source_dir))
  protNormCoreQuiet(shiny::isolate(adoptDIANativeSession(imported, fixture$workflow, session, paths$source_dir, paths,
    replace = replace)))
  session$flushReact()
  for (i in seq_len(40L)) session$elapse(100)
}

test_that("LFQ: a load after a stopped filter empties the summaries; a load that is not made leaves them", {
  skip_if_not(workflowOwnerCapable())
  result <- usfDrive(make = usfSignal(protNormCoreOwner), type = "LFQ", managed = FALSE, steps = function(press, seen) {
    do.call(press, list("run_normalization", ruv_mode = "skip"))
    press("apply_correlation_filter")
    archive <- usfArchive(seen$fixture)
    threshold <- usfThreshold(list(manager = seen$fixture$manager))
    seen$break_figures()
    press("apply_correlation_filter", min_pearson_correlation_threshold = threshold)
    seen$mend()
    seen$stopped <- seen$correlation_text()
    seen$not_made <- tryCatch({
      usfLoad(seen$fixture, archive, replace = FALSE)
      "loaded"
    }, error = function(e) class(e)[[1L]])
    seen$kept <- seen$correlation_text()
    usfLoad(seen$fixture, archive)
    seen$loaded <- seen$correlation_text()
  })
  expect_identical(result$stopped, usfStoppedText)
  expect_identical(result$not_made, "prot_session_confirm")
  expect_identical(result$kept, usfStoppedText)
  expect_identical(result$loaded, "")
})

# The limpa fixture cannot write a session file, so only the tab's signal of a load is raised here.
usfSignalLoad <- function(fixture) {
  fixture$workflow$native_session_restored <- Sys.time()
  session <- shiny::getDefaultReactiveDomain()
  session$flushReact()
  for (i in seq_len(40L)) session$elapse(100)
}

test_that("on DIA with limpa, a load empties both summaries after a stopped filter", {
  skip_if_not(workflowOwnerCapable())
  result <- usfDrive(make = usfSignal(protNormW1LimpaOwner), managed = FALSE, steps = function(press, seen) {
    press("run_normalization")
    press("apply_correlation_filter")
    press("apply_ruv_covariates")
    seen$break_figures()
    press("apply_correlation_filter", min_pearson_correlation_threshold =
      usfThreshold(list(manager = seen$fixture$manager)))
    seen$mend()
    seen$stopped <- seen$correlation_text()
    usfSignalLoad(seen$fixture)
    seen$loaded <- c(seen$correlation_text(), seen$ruv_text())
  })
  expect_identical(result$stopped, usfStoppedText)
  expect_identical(result$loaded, c("", ""))
})

test_that("on DIA with limpa, Compute after a load does not bring back the earlier filter's summary", {
  skip_if_not(workflowOwnerCapable())
  result <- usfDrive(make = usfSignal(protNormW1LimpaOwner), managed = FALSE, steps = function(press, seen) {
    press("run_normalization")
    press("apply_correlation_filter")
    usfSignalLoad(seen$fixture)
    seen$loaded <- seen$correlation_text()
    press("apply_ruv_covariates")
    seen$computed <- seen$correlation_text()
    seen$ruv <- seen$ruv_text()
  })
  expect_identical(result$loaded, "")
  expect_identical(result$computed, "")
  expect_match(result$ruv, "RUV-III covariates appended", fixed = TRUE)
})
