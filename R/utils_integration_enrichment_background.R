# KIT-361: the integration Enrichment tab's STRING query and the pathway-table download as cancellable background tasks
# (KIT-412's helper, `backgroundTaskStart`; conventions/R-shiny.md: long work leaves the app's process).
#
# The run is split at the existing `query` seam of `runIntegrationEnrichment`:
#  - phase A (main process, no key): the call runs to the query, which only captures its arguments;
#  - phase S (a child process): `integrationStringBackgroundBody` queries STRING;
#  - phase B (main process, no key): the call runs again with a query that returns the child's answer after the kernel's
#    own check that it is the answer to this list; every record row, the stored answer and the head entry are written
#    here, by the lines that write them today.
#
# The key travels in one place: `args$api_key` on the STRING child's standard input (never the environment, the command
# line, a file or a log). It is read, the field emptied, the child started and the key dropped in
# `integrationStringLaunch`, a function that makes no closure; nothing stored on the tab's state is built in its frame.

#' The R code the STRING child runs (the helper's code string; `args` and `progress` are in scope there).
#' @noRd
INTEGRATION_STRING_BACKGROUND_CODE <- "asNamespace(\"MultiScholaR\")[[\"integrationStringBackgroundBody\"]](args, progress)"

#' The R code the pathway-table download child runs. It gets no key.
#' @noRd
INTEGRATION_DOWNLOAD_BACKGROUND_CODE <- "asNamespace(\"MultiScholaR\")[[\"integrationDownloadBackgroundBody\"]](args, progress)"

#' The STRING query of phase A: it does not query. It stops the call with a condition (not an error) that carries what
#' would have been sent, so the call leaves exactly what a refused query leaves today: the saved ranking.
#' @noRd
integrationStringCapture <- function(ranked, api_key, species, options) {
    stop(structure(class = c("integration_string_captured", "condition"),
        list(message = "the STRING query was captured", call = NULL, ranked = ranked, species = species, options = options)))
}

#' The STRING query of phase B: the child's answer, after the kernel's own comparison (the SHA-256 of the identifiers,
#' the species, the false discovery rate and the rank direction; A361-07). Another list refuses before any record row.
#' @param response The child's answer (`integrationStringRankedEnrichment()`'s value).
#' @return A function with the query's signature.
#' @noRd
integrationStringReplay <- function(response) {
    force(response)
    function(ranked, api_key, species, options) {
        if (!integrationStringResponseMatches(response, ranked, species, options$ge_fdr, options$rank_direction)) {
            integrationEnrichmentRefuse("integration_enrichment_response_mismatch")
        }
        response
    }
}

#' The body of the STRING child (KIT-361). It queries STRING with the key it was given and returns a plain outcome: the
#' answer, or a refusal as plain data (A361-04). Nothing is thrown: every condition, from the argument checks on, is
#' caught here, the warnings and messages are recorded and muffled, and the whole outcome is passed through
#' `integrationRedactKey` before it leaves, so the helper's own error branch (which does not redact) is never reached
#' with the key in scope. `showWarnCalls` and `showErrorCalls` are off so that Rscript prints no call text.
#' @param args `list(ranked, species, options, api_key)`.
#' @param progress The helper's progress function (unused: the call has no callback).
#' @return `list(kind = "response", response, warnings, messages)` or `list(kind = "refused", class, message, fields,
#'   warnings, messages)`.
#' @noRd
integrationStringBackgroundBody <- function(args, progress) {
    options(showWarnCalls = FALSE, showErrorCalls = FALSE)
    key <- args$api_key
    seen <- new.env(parent = emptyenv())
    seen$warnings <- character()
    seen$messages <- character()
    outcome <- tryCatch(
        withCallingHandlers(
            list(kind = "response", response = integrationStringRankedEnrichment(args$ranked, args$api_key, args$species,
                args$options)),
            warning = function(w) {
                seen$warnings <- c(seen$warnings, conditionMessage(w))
                invokeRestart("muffleWarning")
            },
            message = function(m) {
                seen$messages <- c(seen$messages, conditionMessage(m))
                invokeRestart("muffleMessage")
            }),
        error = function(e) c(list(kind = "refused"), backgroundPlainCondition(e)))
    outcome$warnings <- seen$warnings
    outcome$messages <- seen$messages
    integrationRedactKey(outcome, key)
}

#' The body of the pathway-table download child. No key. A refusal is returned as plain data.
#' @param args `list(database, organism)`.
#' @return `list(kind = "mapping", mapping)` or `list(kind = "refused", class, message, fields)`.
#' @noRd
integrationDownloadBackgroundBody <- function(args, progress) {
    options(showWarnCalls = FALSE, showErrorCalls = FALSE)
    tryCatch(
        list(kind = "mapping", mapping = if (identical(args$database, "kegg")) integrationDownloadKeggMapping(args$organism) else
            integrationDownloadReactomeMapping()),
        error = function(e) c(list(kind = "refused"), backgroundPlainCondition(e)))
}

#' Read the key, empty the field, start the STRING child and drop the key (A361-03). One function, no closure: the key is
#' bound in this frame only, and this frame ends when the function returns. The tab's stored closures are built elsewhere.
#' @param launcher The helper (`backgroundTaskStart`; tests pass a stand-in).
#' @param captured Phase A's capture (`ranked`, `species`, `options`).
#' @param input The tab's inputs.
#' @param session The tab's session.
#' @return The task; NULL when there is no usable key (nothing was started); an error condition when the child could not
#'   be started.
#' @noRd
integrationStringLaunch <- function(launcher, captured, input, session) {
    key <- input$string_key
    shiny::updateTextInput(session, "string_key", value = "")
    if (!is.character(key) || length(key) != 1L || is.na(key) || !nzchar(trimws(key))) return(NULL)
    task <- tryCatch(launcher(INTEGRATION_STRING_BACKGROUND_CODE, list(ranked = captured$ranked, species = captured$species,
        options = captured$options, api_key = key)), error = integrationLaunchFailed)
    key <- NULL
    task
}

#' A failed start of a background child, as the value of the launch (the condition itself, no key in it).
#' @noRd
integrationLaunchFailed <- function(e) e

# --- The tab's one background state ---

#' The tab's background state (one per module instance): the `ExtendedTask` that waits for a child's end, the running
#' task and the handler of its end. The clean-up when the session ends is registered here.
#' @param session The module's session.
#' @noRd
integrationEnrichBackgroundState <- function(session) {
    state <- new.env(parent = emptyenv())
    state$active <- FALSE
    state$kind <- NULL
    state$serial <- 0L
    state$task <- NULL
    state$handler <- NULL
    shiny::withReactiveDomain(session, {
        # The child is started by the caller; the task only waits for its end and hands the outcome to the handler of
        # the invocation that started it. It receives `list(task, serial)`, never an argument of the child.
        state$extended <- shiny::ExtendedTask$new(function(spec) {
            promises::then(backgroundTaskPromise(spec$task), function(result) {
                if (is.function(state$handler) && identical(spec$serial, state$serial)) {
                    state$handler(result)
                } else {
                    tryCatch(spec$task$cleanup(), error = function(e) NULL)
                }
                invisible(NULL)
            })
        })
    })
    session$onSessionEnded(function() {
        # The window was closed during a task: the child goes, its folder with it, and no closure is kept.
        if (isTRUE(state$active) && !is.null(state$task)) {
            state$active <- FALSE
            tryCatch(state$task$cancel(), error = function(e) NULL)
            tryCatch(state$task$cleanup(), error = function(e) NULL)
            state$task <- NULL
            state$handler <- NULL
        }
    })
    state
}

#' Whether the tab's STRING query and download go to a background task: the application is running (or the test option),
#' test mode is off and the call is the package's own (an injected stand-in keeps today's synchronous code).
#' @noRd
integrationEnrichBackgroundRoute <- function(call, package_default) {
    omicEnrichBackgroundRoute() && identical(call, package_default)
}

#' End the running task, if any: kill the child and hand `status` to the handler. Idle: nothing happens (A361-06).
#' @param status `"cancelled"` or `"stale"`.
#' @param kind NULL, or the only kind of task this ends.
#' @noRd
endIntegrationEnrich <- function(state, status = "cancelled", kind = NULL) {
    if (!isTRUE(state$active) || (!is.null(kind) && !identical(state$kind, kind))) return(invisible(NULL))
    if (!is.null(state$task)) tryCatch(state$task$cancel(), error = function(e) NULL)
    if (is.function(state$handler)) state$handler(list(status = status))
    invisible(NULL)
}

#' Enable or disable the tab's Run and Download buttons.
#' @noRd
integrationEnrichSetButtons <- function(session, enabled) {
    shiny::withReactiveDomain(session, tryCatch({
        change <- if (enabled) shinyjs::enable else shinyjs::disable
        change("run")
        change("download")
    }, error = function(e) log_warn(paste("The Run and Download buttons could not be changed:", conditionMessage(e)))))
    invisible(NULL)
}

#' The working notice with its Cancel button (the tab's static markup stays as it is).
#' @noRd
integrationEnrichWorkingUi <- function(session, text, texts) {
    shiny::tagList(text, shiny::actionButton(session$ns("enrich_cancel"), texts[["enrich_cancel"]], class = "btn-sm"))
}

#' Put a started task under the tab's control: the state is active, the Run and Download buttons are disabled, the notice
#' with Cancel is shown and the `ExtendedTask` waits for the child's end. Every ending (success, refusal, crash, cancel,
#' stale) runs the same tear-down first: the notice is removed, the task's folder and the stored closures are cleared and
#' the buttons are enabled. Only then does `finish` get the child's value.
#' @param task The started task (`backgroundTaskStart`'s value).
#' @param kind `"run"` or `"download"`.
#' @param working The working notice's text.
#' @param cancelled The text after a cancel.
#' @param finish `function(value)`: the end of a task that returned a value (phase B), in the tab's session.
#' @param stale `function()`: an end after the model changed (run only).
#' @return TRUE; FALSE when the task could not be waited for (the child is stopped, the tab is idle).
#' @noRd
integrationEnrichBegin <- function(session, state, task, kind, texts, working, cancelled, finish, stale = NULL) {
    state$serial <- state$serial + 1L
    serial <- state$serial
    state$active <- TRUE
    state$kind <- kind
    state$task <- task
    notify <- function(text, type, id = NULL, duration = NULL) {
        shiny::showNotification(text, type = type, duration = duration, id = id, session = session)
    }
    teardown <- function() {
        state$active <- FALSE
        if (!is.null(state$task)) tryCatch(state$task$cleanup(), error = function(e) NULL)
        state$task <- NULL
        state$handler <- NULL
        shiny::removeNotification("enrich_working", session = session)
        integrationEnrichSetButtons(session, TRUE)
        invisible(NULL)
    }
    crashed <- function(detail) {
        notify(paste(c(texts[["enrich_crashed"]], detail), collapse = " "), "error", "enrich_crashed")
    }
    # A late end of an older or cancelled task answers nothing; the handler answers once, in the tab's scope.
    state$handler <- function(result) {
        if (!identical(state$serial, serial) || !isTRUE(state$active)) return(invisible(NULL))
        teardown()
        shiny::withReactiveDomain(session, shiny::isolate(tryCatch({
            status <- result$status
            if (identical(status, "cancelled")) {
                notify(cancelled, "warning", "enrich_cancelled")
            } else if (identical(status, "stale")) {
                if (is.function(stale)) stale()
            } else if (identical(status, "ok")) {
                finish(result$value)
            } else {
                detail <- if (!is.null(result$exit_status) && !is.na(result$exit_status)) {
                    sprintf("(exit status %s)", result$exit_status)
                }
                crashed(detail)
            }
        }, error = function(e) {
            log_warn(paste("The end of the enrichment task could not be handled:", conditionMessage(e)))
            crashed(NULL)
        })))
        invisible(NULL)
    }
    shiny::removeNotification("enrich_cancelled", session = session)
    shiny::removeNotification("enrich_crashed", session = session)
    shiny::showNotification(integrationEnrichWorkingUi(session, working, texts), id = "enrich_working", duration = NULL,
        closeButton = FALSE, session = session)
    integrationEnrichSetButtons(session, FALSE)
    started <- tryCatch({
        shiny::withReactiveDomain(session, state$extended$invoke(list(task = task, serial = serial)))
        TRUE
    }, error = function(e) {
        log_warn(paste("The enrichment background task could not be waited for:", conditionMessage(e)))
        FALSE
    })
    if (!started) {
        tryCatch(task$cancel(), error = function(e) NULL)
        teardown()
        crashed(NULL)
    }
    started
}

#' Run the STRING enrichment of the tab as a background task (A361-02). Phase A runs here without the key; the child is
#' started by `integrationStringLaunch`; phase B runs when the child ends.
#' @param accept `function(run)`: the tab's own acceptance of a finished run (as the synchronous route has it).
#' @param fail `function(refusal)`: shows a refusal (`integrationRefusalText`'s value) on the tab.
#' @noRd
integrationStringRunBackground <- function(session, input, state, workflow_data, manager, request, mapping, texts,
    withProgressFn, accept, fail, time_limit) {
    model_id <- workflow_data$integration_model$reference$entity_id
    captured <- tryCatch(withProgressFn(message = texts[["enrich_running"]], value = 0.5,
        runIntegrationEnrichment(manager, request, api_key = NULL, mapping = mapping, query = integrationStringCapture,
            time_limit = time_limit)),
        integration_string_captured = function(captured) captured,
        error = function(error) {
            fail(integrationRefusalText(error, texts))
            NULL
        })
    if (is.null(captured)) return(invisible(NULL))
    if (!inherits(captured, "integration_string_captured")) {
        fail(integrationRefusalText(simpleError("the STRING query was not reached"), texts))
        return(invisible(NULL))
    }
    launcher <- getOption("multischolar.background_launcher", backgroundTaskStart)
    task <- integrationStringLaunch(launcher, captured, input, session)
    if (is.null(task)) {
        # No usable key: the refusal the synchronous route gives at the query.
        fail(integrationRefusalText(tryCatch(integrationEnrichmentRefuse("integration_enrichment_key_missing"),
            error = function(error) error), texts))
        return(invisible(NULL))
    }
    if (inherits(task, "condition")) {
        log_warn(paste("The STRING background task could not start:", conditionMessage(task)))
        shiny::showNotification(texts[["enrich_crashed"]], type = "error", duration = NULL, id = "enrich_crashed",
            session = session)
        return(invisible(NULL))
    }
    integrationStringBegin(session, state, task, workflow_data, manager, request, mapping, texts, model_id, accept, fail,
        time_limit)
    invisible(NULL)
}

#' Put the started STRING task under the tab's control and say what its end does (phase B). Its own function, so that the
#' closures stored on the tab's state are not built in `integrationStringRunBackground`'s frame. Its arguments are unforced
#' promises, which keep that frame (input, launcher, captured, task) alive while the task runs; that frame holds no key
#' (A361-03).
#' @noRd
integrationStringBegin <- function(session, state, task, workflow_data, manager, request, mapping, texts, model_id, accept,
    fail, time_limit) {
    finish <- function(value) {
        if (identical(value$kind, "refused")) return(fail(integrationRefusalText(backgroundRebuildCondition(value), texts)))
        current <- identical(workflow_data$state_manager, manager) &&
            identical(workflow_data$integration_model$reference$entity_id, model_id)
        if (!current) {
            shiny::showNotification(texts[["enrich_stale"]], type = "warning", duration = NULL, id = "enrich_stale",
                session = session)
            return(invisible(NULL))
        }
        run <- tryCatch(runIntegrationEnrichment(manager, request, api_key = NULL, mapping = mapping,
            query = integrationStringReplay(value$response), time_limit = time_limit),
            error = function(error) {
                fail(integrationRefusalText(error, texts))
                NULL
            })
        if (!is.null(run)) accept(run)
        invisible(NULL)
    }
    stale <- function() {
        shiny::showNotification(texts[["enrich_stale"]], type = "warning", duration = NULL, id = "enrich_stale",
            session = session)
    }
    integrationEnrichBegin(session, state, task, "run", texts, working = texts[["enrich_running_string_background"]],
        cancelled = texts[["enrich_cancelled"]], finish = finish, stale = stale)
}

#' Download the KEGG or Reactome tables as a background task (D361-A). No key. The tables go to `accept(mapping)`.
#' @noRd
integrationDownloadRunBackground <- function(session, state, database, organism, texts, accept, fail) {
    launcher <- getOption("multischolar.background_launcher", backgroundKeylessTaskStart)
    task <- tryCatch(launcher(INTEGRATION_DOWNLOAD_BACKGROUND_CODE, list(database = database, organism = organism)),
        error = integrationLaunchFailed)
    if (inherits(task, "condition")) {
        log_warn(paste("The download background task could not start:", conditionMessage(task)))
        shiny::showNotification(texts[["enrich_crashed"]], type = "error", duration = NULL, id = "enrich_crashed",
            session = session)
        return(invisible(NULL))
    }
    finish <- function(value) {
        if (identical(value$kind, "refused")) return(fail(integrationRefusalText(backgroundRebuildCondition(value), texts)))
        accept(value$mapping)
        invisible(NULL)
    }
    integrationEnrichBegin(session, state, task, "download", texts, working = texts[["enrich_downloading_background"]],
        cancelled = texts[["enrich_download_cancelled"]], finish = finish)
    invisible(NULL)
}
