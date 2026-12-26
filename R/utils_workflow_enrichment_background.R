# KIT-418: the pieces of the Enrichment run that go to a background child (`backgroundTaskStart`) and back. Two hops:
# stage 1, the supplied reference's annotation fetch on a cache miss, and stage 2, the kernel `processEnrichments`.
# The state work (reading the DA, the record rows, the saved product, the state) stays in the main process.

#' Stage 1 of the background route: the plain arguments of a supplied reference's annotation fetch, or NULL when
#' there is nothing to fetch in a child (a shipped reference reads a file; a cached table is a hit). The cache test is
#' the one `getUniprotAnnotations` applies. The body is `enrichmentFetchBody`, its replay `workflowEnrichmentFetchReplay`.
#' @param stored `readReferenceMapping`'s value (`mapping`, `record`).
#' @param project_dir The project folder.
#' @return NULL or a `workflow_enrichment_pending_fetch` with `body`, `replay` (the name of the function that turns the
#'   child's outcome into the `fetch` of `workflowEnrichmentPrepare`) and `args`.
#' @noRd
workflowEnrichmentPendingFetch <- function(stored, project_dir) {
    v <- stats::setNames(stored$record$value, stored$record$field)
    if (!identical(v[["reference_supplied"]], "TRUE")) return(NULL)
    cache_file <- file.path(referenceAnnotationCacheDir(v, project_dir), "uniprot_annotations.RDS")
    if (identical(uniprotCacheStatus(cache_file, TRUE)$status, "hit")) return(NULL)
    structure(list(body = "enrichmentFetchBody", replay = "workflowEnrichmentFetchReplay",
        args = list(mapping = stored$mapping, record = stored$record, project_dir = project_dir)),
        class = "workflow_enrichment_pending_fetch")
}

#' The `fetch` of `workflowEnrichmentPrepare` for a pending hop whose child ended: the hop's own replay, tagged with the
#' arguments the child was started with, so that Prepare can refuse when the stored mapping is no longer the one
#' fetched for (I418-02).
#' @param pending A `workflow_enrichment_pending_fetch`.
#' @param result The child's collected outcome.
#' @noRd
workflowEnrichmentPendingReplay <- function(pending, result) {
    replay <- match.fun(pending$replay)(result)
    attr(replay, "args") <- pending$args
    replay
}

#' DRAFT wording (the owner sets it): the notice when the reference mapping changed while the fetch was running.
#' @noRd
workflowEnrichmentMappingChangedNotice <- function() {
    paste("The enrichment analysis was stopped because the reference mapping changed while it was running.",
        "No results were saved. Run it again.")
}

#' The body of stage 1, run in the child: the reference annotation fetch with the UniProt record rows collected, not
#' written (the child has no state owner), and the last classed condition and any error as plain data.
#' @param args `list(mapping, record, project_dir)`.
#' @param progress Unused (the fetch has no progress callback).
#' @return `list(value, last_condition, rows, error)`; the main process replays it (`workflowEnrichmentFetchReplay`).
#' @noRd
enrichmentFetchBody <- function(args, progress = NULL) {
    rows <- list()
    lastCondition <- NULL
    keep <- function(w) lastCondition <<- w
    old <- options(multischolar.uniprot_record_sink = function(release, release_kind, summary) {
        rows[[length(rows) + 1L]] <<- list(release = release, kind = release_kind, summary = summary)
        invisible(NULL)
    })
    on.exit(options(old), add = TRUE)
    error <- NULL
    value <- tryCatch(
        withCallingHandlers(
            referenceAnnotationTable(args$mapping, args$record, project_dir = args$project_dir),
            prot_annotation_uniprot_empty = keep, prot_annotation_uniprot_incomplete = keep),
        error = function(e) {
            error <<- backgroundPlainCondition(e, redactUniprotDetail)
            NULL
        })
    list(value = value,
        last_condition = if (!is.null(lastCondition)) backgroundPlainCondition(lastCondition, redactUniprotDetail),
        rows = rows, error = error)
}

#' The replay of stage 1 in the main process: the `fetch` of `workflowEnrichmentPrepare`. It writes the collected record
#' rows in order, signals the last classed condition and re-raises the error as the in-process fetch does, then returns
#' what `referenceAnnotationTable` returned.
#' @param result `enrichmentFetchBody`'s collected outcome (`status`, `value`), or a `crashed` collection.
#' @noRd
workflowEnrichmentFetchReplay <- function(result) {
    function() {
        if (!identical(result$status, "ok")) {
            detail <- redactUniprotDetail(result$message %||% "the background fetch ended without a result")
            recordUniprotOutcome(NA_character_, "failed", sprintf("annotation failed: %s", detail))
            stop(markUniprotRecorded(simpleError(detail), "processing_failed", list(detail = detail, stage = "background")))
        }
        value <- result$value
        for (row in value$rows) recordUniprotOutcome(row$release, row$kind, row$summary)
        if (!is.null(value$last_condition)) warning(backgroundRebuildCondition(value$last_condition))
        if (!is.null(value$error)) stop(backgroundRebuildCondition(value$error))
        value$value
    }
}

#' The kernel's arguments as plain data for the child: the S4 `da_results` becomes its three slots, the `da_data` list
#' with its attributes (`significance_column`, KIT-325) and readr's `problems` attribute, an external pointer, dropped.
#' @param arguments `enrichmentKernelArguments` of the run.
#' @return A list with `da_results` replaced by `list(contrasts, da_data, design_matrix)`.
#' @noRd
enrichmentPlainKernelArguments <- function(arguments) {
    da_results <- arguments$da_results
    da_data <- da_results@da_data
    for (name in seq_along(da_data)) {
        if (is.data.frame(da_data[[name]])) attr(da_data[[name]], "problems") <- NULL
    }
    arguments$da_results <- list(contrasts = da_results@contrasts, da_data = da_data,
        design_matrix = da_results@design_matrix)
    arguments
}

#' The inverse of `enrichmentPlainKernelArguments`, in the child. The `da_data` attributes are set again from what was
#' sent, so a slot assignment that drops them cannot change the significance column.
#' @noRd
enrichmentRebuildKernelArguments <- function(arguments) {
    sent <- arguments$da_results
    rebuilt <- methods::new("da_results_for_enrichment", contrasts = sent$contrasts, da_data = sent$da_data,
        design_matrix = sent$design_matrix)
    if (!identical(attributes(rebuilt@da_data), attributes(sent$da_data))) attributes(rebuilt@da_data) <- attributes(sent$da_data)
    arguments$da_results <- rebuilt
    arguments
}

#' The body of stage 2, run in the child (and in process by the parity test): the kernel on the rebuilt arguments with
#' the two condition classes it reports by `signalCondition` collected as plain data, not muffled. The kernel is called
#' with arguments bound to names, so an error's call stack prints names, not tables.
#' @param args `enrichmentPlainKernelArguments`' value.
#' @param progress `function(current, total)` or NULL.
#' @return `list(value, conditions, error)`; the main process replays it (`workflowEnrichmentKernelReplay`).
#' @noRd
enrichmentKernelBody <- function(args, progress = NULL) {
    if (is.function(progress)) progress(0, 1)
    arguments <- enrichmentRebuildKernelArguments(args)
    conditions <- list()
    collect <- function(cnd) {
        conditions[[length(conditions) + 1L]] <<- backgroundPlainCondition(cnd, redactUniprotDetail)
        NULL
    }
    call <- as.call(c(list(as.name("processEnrichments")),
        lapply(stats::setNames(nm = names(arguments)), function(name) bquote(arguments[[.(name)]]))))
    error <- NULL
    # G3-41: as in process, the first list without an answer ends the kernel.
    stopped <- function(cnd) {
        collect(cnd)
        invokeRestart("multischolar_enrichment_stop")
    }
    value <- withRestarts(tryCatch(
        withCallingHandlers(eval(call),
            multischolar_enrichment_service_failure = stopped, multischolar_enrichment_no_identifiers = collect),
        error = function(e) {
            error <<- backgroundPlainCondition(e, redactUniprotDetail)
            NULL
        }), multischolar_enrichment_stop = function() NULL)
    if (is.function(progress)) progress(1, 1)
    list(value = value, conditions = conditions, error = error)
}

#' The replay of stage 2 in the main process: the `process_fn` of `workflowEnrichmentFinish`. It signals the kernel's
#' conditions in order (the declaration's handlers judge them as they judge the in-process kernel's), re-raises the
#' kernel's error, then returns the `EnrichmentResults`.
#' @param result `enrichmentKernelBody`'s collected outcome (`status`, `value`), or a `crashed` collection.
#' @return A function taking the kernel's arguments, which it ignores: the child ran them.
#' @noRd
workflowEnrichmentKernelReplay <- function(result) {
    function(...) {
        if (!identical(result$status, "ok")) {
            stop(redactUniprotDetail(result$message %||% "the background enrichment ended without a result"), call. = FALSE)
        }
        value <- result$value
        for (plain in value$conditions) signalCondition(backgroundRebuildCondition(plain))
        if (!is.null(value$error)) stop(backgroundRebuildCondition(value$error))
        value$value
    }
}

#' Move what the child wrote into the pathway folder, replacing a file of the same name as the in-process run does. A
#' rename on the same file system; a copy then remove when a rename fails.
#' @param from,to Folders.
#' @noRd
enrichmentMoveOutputs <- function(from, to) {
    files <- list.files(from, recursive = TRUE, all.files = TRUE, no.. = TRUE)
    stuck <- character()
    for (file in files) {
        target <- file.path(to, file)
        dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
        moved <- isTRUE(suppressWarnings(file.rename(file.path(from, file), target)))
        if (!moved) moved <- isTRUE(suppressWarnings(file.copy(file.path(from, file), target, overwrite = TRUE)))
        if (!moved) stuck <- c(stuck, file)
    }
    # I418-06: as the clusterProfiler route's own write does, a result file that cannot be replaced fails the run
    # before anything is saved, rather than leaving a stale file beside a saved state.
    if (length(stuck)) {
        stop(sprintf("The enrichment result files could not be written to the pathway folder (%s). Close any program that has them open, then run the analysis again.",
            paste(stuck, collapse = ", ")), call. = FALSE)
    }
    invisible(files)
}
