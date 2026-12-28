# KIT-418: the Enrichment run as a cancellable background task (conventions/R-shiny.md: long work leaves the app's
# process). The run is `workflowEnrichmentPrepare` (main), an optional stage 1 (the supplied reference's annotation
# fetch on a cache miss, a child), `workflowEnrichmentPrepare` again with the fetch's replay, stage 2 (the kernel, a
# child) and `workflowEnrichmentFinish` (main: the identity, the saved product, the record rows, the state). Every state
# write stays in the main process. The helper is KIT-412's (`backgroundTaskStart`).

#' Whether the Enrichment run goes to a background task: the application is running and test mode is off. The option
#' `multischolar.enrichment_background` switches the route on for tests.
#' @noRd
omicEnrichBackgroundRoute <- function() {
  isTRUE(getOption("multischolar.enrichment_background", FALSE)) || (isTRUE(shiny::isRunning()) && !is_test_mode())
}

#' The tab's one background-run state: the `ExtendedTask` that waits for a child's end, the running task and the handler
#' of its end. Created once per tab session, with the clean-up when the session ends.
#' @noRd
omicEnrichBackgroundState <- function(session) {
  state <- new.env(parent = emptyenv())
  state$active <- FALSE
  state$serial <- 0L
  state$stage <- 0L
  state$task <- NULL
  state$handler <- NULL
  state$progress_observer <- NULL
  state$teardown <- NULL
  shiny::withReactiveDomain(session, {
    state$changed <- shiny::reactiveVal(0L) # the page reads it: a run started or ended
    # The child is started by the caller (so that a start failure reaches the in-process fallback); the task only
    # waits for its end and hands the outcome to the handler of the stage that started it.
    state$extended <- shiny::ExtendedTask$new(function(spec) {
      promises::then(backgroundTaskPromise(spec$task), function(result) {
        if (is.function(state$handler) && identical(spec$serial, state$serial) && identical(spec$stage, state$stage)) {
          state$handler(result)
        } else {
          tryCatch(spec$task$cleanup(), error = function(e) NULL)
        }
        invisible(NULL)
      })
    })
  })
  session$onSessionEnded(function() {
    # The window was closed during a run: the child goes, and its folders with it.
    if (isTRUE(state$active) && !is.null(state$task)) {
      tryCatch(state$task$cancel(), error = function(e) NULL)
      if (is.function(state$teardown)) tryCatch(state$teardown(), error = function(e) NULL)
    }
  })
  state
}

#' Tell the page that a background run started or ended.
#' @noRd
omicEnrichBackgroundChanged <- function(state) {
  if (is.function(state$changed)) state$changed(shiny::isolate(state$changed()) + 1L)
  invisible(NULL)
}

#' Cancel the running Enrichment task: kill the child, close the notice, leave the tab and the results as before.
#' @noRd
cancelOmicEnrich <- function(state) {
  if (!isTRUE(state$active)) return(invisible(NULL))
  if (!is.null(state$task)) tryCatch(state$task$cancel(), error = function(e) NULL)
  if (is.function(state$handler)) state$handler(list(status = "cancelled"))
  invisible(NULL)
}

#' DRAFT wording (the owner sets it): the working notice of the background run, with its Cancel button.
#' @noRd
omicEnrichWorkingUi <- function(session) {
  shiny::tagList(
    "Running the enrichment analysis. This can take several minutes. You can wait here, or press Cancel to stop it.",
    shiny::actionButton(session$ns("enrichment_cancel"), "Cancel", class = "btn-sm msr-cancel"))
}

#' DRAFT wording (the owner sets it): the notice after a cancelled run.
#' @noRd
omicEnrichCancelNotice <- function() {
  "The enrichment analysis was cancelled. No results were saved. Run it again when you are ready."
}

#' DRAFT wording (the owner sets it): the notice when the differential analysis changed while the run was going.
#' @noRd
omicEnrichStaleNotice <- function() {
  paste("The enrichment analysis was stopped because the differential analysis changed while it was running.",
    "No results were saved. Run it again.")
}

#' The progress window of a background run, behind four closures (the Run's `withProgress` is scoped to a blocking call).
#' @noRd
omicEnrichProgressOpen <- function(session) {
  progress <- shiny::Progress$new(session, min = 0, max = 1)
  progress$set(message = "Running enrichment analysis...", value = 0)
  list(inc = function(amount, detail) progress$inc(amount, detail = detail),
    set = function(value, detail) progress$set(value = value, detail = detail), close = function() progress$close())
}

#' Enable or disable the Run button of this tab.
#' @noRd
omicEnrichSetRunEnabled <- function(session, enabled) {
  shiny::withReactiveDomain(session, tryCatch(
    if (enabled) shinyjs::enable("run_enrichment_analysis") else shinyjs::disable("run_enrichment_analysis"),
    error = function(e) log_warn(paste("The Run button could not be changed:", conditionMessage(e)))))
  invisible(NULL)
}

#' Start the Enrichment run as a background task. The Run button is disabled and a Cancel button is shown until the
#' run ends. A start failure runs the same step in process, with no Cancel.
#' @param state `omicEnrichBackgroundState`.
#' @param parameters The run's parameters (as the in-process run builds them).
#' @noRd
startOmicEnrichBackground <- function(session, state, tab, workflowData, experimentPaths, config, parameters, ran,
    unfinished = function(...) NULL) {
  if (isTRUE(state$active)) return(invisible(NULL))
  owner <- getDIAActiveManager()
  captured <- tab$da_results_data
  state$serial <- state$serial + 1L
  serial <- state$serial
  state$active <- TRUE
  state$cancelled <- FALSE
  omicEnrichBackgroundChanged(state)
  state$task <- NULL
  run <- new.env(parent = emptyenv())
  run$context <- NULL
  run$private_dir <- NULL
  notify <- function(message, type, duration) omicEnrichRememberNotice(session,
    shiny::showNotification(message, type = type, duration = omicEnrichNoticeDuration(type, duration), session = session))
  progress <- list(inc = function(amount, detail) NULL, set = function(value, detail) NULL, close = function() NULL)
  # The manager the run started with (I418-02): a project loaded meanwhile is not this run's.
  started_with <- shiny::isolate(workflowData$state_manager)

  # What every ending does: the window, the folders, the child and the Run button.
  teardown <- function() {
    state$active <- FALSE
    omicEnrichBackgroundChanged(state)
    if (!is.null(state$progress_observer)) state$progress_observer$destroy()
    state$progress_observer <- NULL
    tryCatch(progress$close(), error = function(e) NULL)
    if (!is.null(state$task)) tryCatch(state$task$cleanup(), error = function(e) NULL)
    if (!is.null(run$private_dir)) unlink(path.expand(as.character(run$private_dir)), recursive = TRUE, force = TRUE, expand = FALSE)
    state$task <- NULL
    state$handler <- NULL
    shiny::removeNotification("enrichment_working", session = session)
    omicEnrichSetRunEnabled(session, TRUE)
    invisible(NULL)
  }
  state$teardown <- teardown
  # The tab's ending as the in-process run has it (the source reference is held, success or failure).
  conclude <- function(completed) {
    tab$current_s4_object <- tab$da_results_data$source
    teardown()
    if (isTRUE(completed)) {
      omicEnrichNoteTime(session, "omicEnrichDoneAt")
      ran(parameters)
      omicResultsChanged(workflowData)
      shiny::showNotification(omicEnrichCompletedText(parameters$selected_contrast, tab$all_enrichment_results),
        type = "message", duration = 5, session = session)
      cat("=== ENRICHMENT ANALYSIS COMPLETED ===\n")
    }
    invisible(completed)
  }
  failed <- function(e) {
    message(sprintf("*** ERROR in enrichment analysis: %s", conditionMessage(e)))
    cat(sprintf("*** ERROR in enrichment analysis: %s ***\n", conditionMessage(e)))
    omicEnrichRememberNotice(session, shiny::showNotification(sprintf("Error in enrichment analysis: %s",
      conditionMessage(e)), type = "error", duration = NULL, session = session))
    unfinished(omicEnrichUnfinishedText(e)) # G3-41
    conclude(FALSE)
  }
  cancelled <- function() {
    state$cancelled <- TRUE
    teardown()
    omicEnrichRememberNotice(session, shiny::showNotification(omicEnrichCancelNotice(), type = "warning", duration = NULL,
      id = "enrichment_cancelled", session = session))
    invisible(FALSE)
  }
  # A stage's end: only the current run's current stage answers, once, in the owner's scope; any failure is the
  # existing error notice (KIT-412's I412-01 pattern: the end arrives from a promise callback).
  guarded <- function(stage, step) {
    function(result) {
      if (!identical(state$serial, serial) || !isTRUE(state$active) || !identical(state$stage, stage)) {
        return(invisible(NULL))
      }
      shiny::withReactiveDomain(session, shiny::isolate(withDIAStateScope(owner, function() {
        tryCatch(if (identical(result$status, "cancelled")) cancelled() else step(result),
          workflow_enrichment_stale = function(e) stale(conditionMessage(e)), error = failed)
      })))
      invisible(NULL)
    }
  }
  # Start one child; FALSE (nothing running, no Cancel shown) when it could not start.
  launch <- function(body, args, step) {
    if (!is.null(state$task)) tryCatch(state$task$cleanup(), error = function(e) NULL) # the previous stage's folder
    state$stage <- state$stage + 1L
    stage <- state$stage
    state$handler <- guarded(stage, step)
    started <- tryCatch({
      launcher <- getOption("multischolar.background_launcher", backgroundTaskStart)
      task <- launcher(sprintf("asNamespace(\"MultiScholaR\")[[\"%s\"]](args, progress)", body), args)
      state$task <- task
      tryCatch(shiny::withReactiveDomain(session, state$extended$invoke(list(task = task, serial = serial, stage = stage))),
        error = function(e) {
          tryCatch(task$cancel(), error = function(e2) NULL)
          tryCatch(task$cleanup(), error = function(e2) NULL)
          stop(e)
        })
      TRUE
    }, error = function(e) {
      log_warn(paste("The enrichment background task could not start:", conditionMessage(e)))
      FALSE
    })
    if (!started) {
      state$task <- NULL
      state$handler <- NULL
      shiny::showNotification("Running enrichment analysis...", id = "enrichment_working", duration = NULL, session = session)
    }
    started
  }
  # Phase B: the kernel's files into the pathway folder, then the state work of the run, in the main process.
  finishRun <- function(replay, moveFrom = NULL) {
    context <- run$context
    if (!is.null(moveFrom)) enrichmentMoveOutputs(moveFrom, context$directories$pathwayDir)
    # `enrichResult` method dispatch needs clusterProfiler loaded, and this process has not loaded it in the split run.
    if (identical(context$method$method, "clusterprofiler")) requireOptionalPackage("clusterProfiler", "the enrichment results")
    held <- holdOmicEnrichRun(tab, workflowEnrichmentFinish(context, replay))
    conclude(isTRUE(held$saved$saved))
  }
  kernelEnded <- function(result) {
    if (!stillCurrent()) return(stale(omicEnrichStaleNotice()))
    finishRun(workflowEnrichmentKernelReplay(result), moveFrom = if (identical(result$status, "ok")) run$private_dir)
  }
  startKernel <- function(context) {
    run$context <- context
    pathway_dir <- context$directories$pathwayDir
    run$private_dir <- tempfile("enrichment_task_", tmpdir = dirname(pathway_dir))
    dir.create(run$private_dir, recursive = TRUE)
    arguments <- enrichmentKernelArguments(context$run_arguments)
    arguments$pathway_dir <- run$private_dir
    if (launch("enrichmentKernelBody", enrichmentPlainKernelArguments(arguments), kernelEnded)) {
      state$progress_observer <- shiny::observe({
        shiny::invalidateLater(500, session)
        if (isTRUE(state$active) && !is.null(state$task)) {
          reported <- tryCatch(state$task$progress(), error = function(e) NULL)
          if (!is.null(reported) && reported$total > 0) {
            progress$set(0.5 + 0.3 * reported$current / reported$total, "Running enrichment analysis...")
          }
        }
      }, domain = session)
      return(invisible(NULL))
    }
    # No child: the kernel runs here, as the in-process run does.
    unlink(path.expand(as.character(run$private_dir)), recursive = TRUE, force = TRUE, expand = FALSE)
    run$private_dir <- NULL
    finishRun(context$kernel)
  }
  # The run's input is still the one it started with (I418-02): the same DA, the same manager.
  stillCurrent <- function() {
    identical(captured, tab$da_results_data) && omicEnrichManifestCurrent(workflowData, captured) &&
      identical(workflowData$state_manager, started_with)
  }
  stale <- function(text) {
    teardown()
    omicEnrichRememberNotice(session, shiny::showNotification(text, type = "warning", duration = NULL,
      id = "enrichment_stale", session = session))
    invisible(FALSE)
  }
  prepare <- function(fetch = NULL, defer = TRUE) {
    context <- workflowEnrichmentPrepare(workflowData, config, captured, parameters, experimentPaths, notify = notify,
      progress = function(value, detail) progress$inc(value, detail), refuse_missing_da = TRUE, fetch = fetch,
      defer_fetch = defer)
    if (!inherits(context, "workflow_enrichment_pending_fetch")) return(startKernel(context))
    fetched <- function(result) {
      if (!stillCurrent()) return(stale(omicEnrichStaleNotice()))
      prepare(fetch = workflowEnrichmentPendingReplay(context, result), defer = FALSE)
    }
    if (!launch(context$body, context$args, fetched)) prepare(defer = FALSE)
  }
  tryCatch({
    shiny::showNotification(omicEnrichWorkingUi(session), id = "enrichment_working", duration = NULL,
      closeButton = FALSE, session = session) # I418-07: the Cancel button stays reachable
    omicEnrichSetRunEnabled(session, FALSE)
    progress <- omicEnrichProgressOpen(session)
    prepare()
  }, error = failed)
  invisible(NULL)
}
