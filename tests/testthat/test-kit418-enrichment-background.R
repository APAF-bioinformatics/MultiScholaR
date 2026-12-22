# KIT-418: the Enrichment run as a cancellable background task (KIT-412's helper). Fakes replace the child launcher
# (`multischolar.background_launcher`) for the module tests; the parity tests run the child's body in process on a real
# project; the lifecycle tests start real child R processes with base-R bodies (the package is not loaded in the child).

library(testthat)

# --- the module's orchestration (Prepare and Finish are stubs; no project) ---------------------------------------------

k418Results <- function() {
    tables <- lapply(1:2, function(i) data.frame(Protein.Ids = c("P00001", "P00002"), fdr_qvalue = c(0.01, 0.2)))
    names(tables) <- c("c1", "c2")
    attr(tables, "significance_column") <- "fdr_value_bh_adjustment"
    methods::new("da_results_for_enrichment", contrasts = tibble::tibble(contrasts = c("c1", "c2")), da_data = tables,
        design_matrix = data.frame(Run = c("S1", "S2")))
}

#' A fake task: `alive` is a flag in the returned environment; `collect` returns `outcome`; counts its cancels.
k418FakeTask <- function(outcome = list(status = "ok", value = list(value = "kernel", conditions = list(), error = NULL))) {
    state <- new.env(parent = emptyenv())
    state$alive <- TRUE
    state$cancels <- 0L
    state$cleanups <- 0L
    state$outcome <- outcome
    state$task <- list(
        is_alive = function() state$alive,
        progress = function() NULL,
        collect = function() state$outcome,
        cancel = function() { state$cancels <- state$cancels + 1L; state$alive <- FALSE; invisible(NULL) },
        cleanup = function() { state$cleanups <- state$cleanups + 1L; invisible(NULL) })
    state
}

#' The tab's server pieces for one Run click on the background route, with every notice, button and window recorded.
#' @param pending TRUE: the first Prepare answers a stage-1 fetch (a `workflow_enrichment_pending_fetch`).
k418Setup <- function(env = parent.frame(), pending = FALSE, current = TRUE, mapping_changed = FALSE) {
    log <- new.env(parent = emptyenv())
    log$notes <- list()
    log$removed <- character()
    log$disabled <- 0L
    log$enabled <- 0L
    log$progress_closed <- 0L
    log$kernel_calls <- 0L
    log$prepares <- list()
    log$finishes <- list()
    log$launched <- list()
    log$rows <- 0L
    log$current <- current
    log$tasks <- list()
    log$root <- withr::local_tempdir(.local_envir = env)
    pathway <- file.path(log$root, "results", "pathway_enrichment")
    dir.create(pathway, recursive = TRUE)
    log$pathway <- pathway
    testthat::local_mocked_bindings(
        showNotification = function(ui, action = NULL, duration = 5, closeButton = TRUE, id = NULL, type = "default",
            session = NULL) {
            log$notes[[length(log$notes) + 1L]] <- list(text = paste(as.character(ui), collapse = " "), id = id,
                type = type, duration = duration, closeButton = closeButton)
            invisible(id)
        },
        removeNotification = function(id, session = NULL) { log$removed <- c(log$removed, id); invisible(NULL) },
        .package = "shiny", .env = env)
    testthat::local_mocked_bindings(
        enable = function(id, ...) { log$enabled <- log$enabled + 1L; invisible(NULL) },
        disable = function(id, ...) { log$disabled <- log$disabled + 1L; invisible(NULL) },
        .package = "shinyjs", .env = env)
    testthat::local_mocked_bindings(
        processEnrichments = function(...) { log$kernel_calls <- log$kernel_calls + 1L; NULL },
        getDIAActiveManager = function() "owner",
        withDIAStateScope = function(owner, fn) fn(),
        omicEnrichManifestCurrent = function(workflowData, held) isTRUE(log$current),
        omicEnrichProgressOpen = function(session) list(inc = function(amount, detail) NULL,
            set = function(value, detail) NULL, close = function() log$progress_closed <- log$progress_closed + 1L),
        recordWorkflowExternalResource = function(...) { log$rows <- log$rows + 1L; invisible(NULL) },
        workflowEnrichmentPrepare = function(workflow, config, manifest, parameters, paths, ..., fetch = NULL,
            defer_fetch = FALSE) {
            log$prepares[[length(log$prepares) + 1L]] <- list(fetch = fetch, defer = defer_fetch)
            if (mapping_changed && is.function(fetch)) {
                rlang::abort(workflowEnrichmentMappingChangedNotice(), class = "workflow_enrichment_stale")
            }
            if (pending && is.null(fetch)) {
                return(structure(list(body = "enrichmentFetchBody", replay = "workflowEnrichmentFetchReplay", args = list(mapping = data.frame(a = 1),
                    record = data.frame(field = "f", value = "v"), project_dir = log$root)),
                    class = "workflow_enrichment_pending_fetch"))
            }
            list(directories = list(pathwayDir = log$pathway), method = list(method = "gprofiler2"),
                kernel = function(...) "in-process kernel",
                run_arguments = list(da_results = k418Results(), taxon_id = 9606, up_cutoff = 0, down_cutoff = 0,
                    q_cutoff = 0.05, pathway_dir = log$pathway, go_annotations = data.frame(Entry = "P00001"),
                    exclude_iea = FALSE, protein_id_column = "Protein.Ids", contrast_names = c("c1", "c2"),
                    correction_method = "gSCS"))
        },
        workflowEnrichmentFinish = function(context, process_fn) {
            log$finishes[[length(log$finishes) + 1L]] <- list(replay = process_fn, files = list.files(log$pathway))
            status <- log$workflow$tab_status # a real reactive bus: read and written by the end of the task
            status$enrichment <- "complete"
            log$workflow$tab_status <- status
            value <- process_fn()
            list(results = value, method = list(method = "gprofiler2", supported = TRUE), contrasts = list(),
                selected = list(found = FALSE), saved = list(saved = TRUE), service = "g:Profiler:e1")
        },
        .env = env)
    withr::local_options(multischolar.enrichment_background = TRUE,
        multischolar.background_launcher = function(code, args) {
            fake <- k418FakeTask()
            log$launched[[length(log$launched) + 1L]] <- list(code = code, args = args)
            log$tasks[[length(log$tasks) + 1L]] <- fake
            fake$task
        }, .local_envir = env)
    log$workflow <- shiny::reactiveValues(tab_status = list())
    log$session <- shiny::MockShinySession$new()
    log$tab <- omicEnrichTabState()
    shiny::isolate(log$tab$da_results_data <- list(source = "held", results = list()))
    log$state <- shiny::withReactiveDomain(log$session, omicEnrichBackgroundState(log$session))
    log$input <- list(selected_contrast = "B_vs_A", organism_taxid = "9606", up_cutoff = 0, down_cutoff = 0,
        q_cutoff = 0.05, correction_method = "gSCS", enable_organism_filter = FALSE)
    log$ran <- 0L
    log$run <- function() {
        utils::capture.output(shiny::isolate(shiny::withReactiveDomain(log$session, runOmicEnrichAnalysis(log$input,
            log$tab, log$workflow, list(), list(id_column = list()), ran = function(...) log$ran <- log$ran + 1L,
            session = log$session, background = log$state))))
    }
    log$cancel <- function() utils::capture.output(shiny::isolate(shiny::withReactiveDomain(log$session,
        cancelOmicEnrich(log$state))))
    log$wait <- function(seconds = 20, until = function() !isTRUE(log$state$active)) {
        deadline <- Sys.time() + seconds
        while (!until() && Sys.time() < deadline) { later::run_now(0.1); log$session$flushReact() }
    }
    log$notice <- function(id) Filter(function(note) identical(note$id, id), log$notes)
    log
}

test_that("KIT-418 (1): the kernel is not run inside the Run observer's frame; a child is started", {
    log <- k418Setup()
    log$run()
    expect_identical(log$kernel_calls, 0L)
    expect_length(log$launched, 1L)
    expect_match(log$launched[[1L]]$code, "enrichmentKernelBody", fixed = TRUE)
    expect_length(log$finishes, 0L)
    expect_false(shiny::isolate(log$tab$analysis_complete))
    expect_true(log$state$active)
})

test_that("KIT-418 (2): the working notice holds a Cancel button with a fixed id, and Run is disabled", {
    log <- k418Setup()
    log$run()
    working <- log$notice("enrichment_working")
    expect_length(working, 1L)
    expect_match(working[[1L]]$text, "enrichment_cancel", fixed = TRUE)
    expect_match(gsub("\\s+", " ", working[[1L]]$text), "Cancel", fixed = TRUE)
    expect_null(working[[1L]]$duration)
    expect_false(working[[1L]]$closeButton) # I418-07: the Cancel button cannot be dismissed
    expect_identical(log$disabled, 1L)
    expect_identical(log$enabled, 0L)
})

test_that("KIT-418 (3): a stage-2 cancel saves nothing, removes its folder, closes the window and enables Run", {
    log <- k418Setup()
    log$run()
    private <- log$launched[[1L]]$args$pathway_dir
    expect_true(dir.exists(private))
    writeLines("x", file.path(private, "partial.tsv"))
    before <- list.files(log$pathway)
    log$cancel()
    expect_identical(log$tasks[[1L]]$cancels, 1L)
    expect_length(log$finishes, 0L)
    expect_false(shiny::isolate(log$tab$analysis_complete))
    expect_false(dir.exists(private))
    expect_identical(list.files(log$pathway), before)
    expect_identical(log$progress_closed, 1L)
    expect_identical(log$tasks[[1L]]$cleanups, 1L)
    expect_true("enrichment_working" %in% log$removed)
    expect_identical(log$enabled, 1L)
    expect_false(log$state$active)
    expect_identical(log$rows, 0L)
    cancelled <- log$notice("enrichment_cancelled")
    expect_length(cancelled, 1L)
    expect_match(cancelled[[1L]]$text, "was cancelled. No results were saved.", fixed = TRUE)
    expect_null(cancelled[[1L]]$duration)
})

test_that("KIT-418 (3b): a stage-1 cancel adds no record row and saves nothing", {
    log <- k418Setup(pending = TRUE)
    log$run()
    expect_match(log$launched[[1L]]$code, "enrichmentFetchBody", fixed = TRUE)
    expect_identical(log$prepares[[1L]]$defer, TRUE)
    log$cancel()
    expect_identical(log$tasks[[1L]]$cancels, 1L)
    expect_identical(log$rows, 0L)
    expect_length(log$finishes, 0L)
    expect_false(log$state$active)
    expect_length(log$notice("enrichment_cancelled"), 1L)
    expect_identical(log$enabled, 1L)
})

test_that("KIT-418 (4): a stage-1 end re-prepares with the replay, then starts stage 2 (the supplied-reference route)", {
    log <- k418Setup(pending = TRUE)
    log$run()
    log$tasks[[1L]]$outcome <- list(status = "ok", value = list(value = list(table = data.frame(Entry = "P00001")),
        last_condition = NULL, rows = list(), error = NULL))
    log$tasks[[1L]]$alive <- FALSE
    log$wait(10, until = function() length(log$launched) >= 2L)
    expect_length(log$prepares, 2L)
    expect_true(is.function(log$prepares[[2L]]$fetch))
    expect_false(log$prepares[[2L]]$defer)
    expect_length(log$launched, 2L)
    expect_match(log$launched[[2L]]$code, "enrichmentKernelBody", fixed = TRUE)
    expect_true(log$state$active)
    expect_identical(log$tasks[[1L]]$cleanups, 1L)
    # The chain runs to completion: the queued second wait ends with stage 2 and the state work follows.
    private <- log$launched[[2L]]$args$pathway_dir
    log$tasks[[2L]]$alive <- FALSE
    log$wait(10)
    expect_length(log$finishes, 1L)
    expect_true(shiny::isolate(log$tab$analysis_complete))
    expect_false(dir.exists(private))
    expect_identical(log$enabled, 1L)
    expect_false(log$state$active)
})

test_that("KIT-418 (4b): the DA, the manager or the mapping changed during stage 1: one stale notice, nothing saved", {
    end_stage_one <- function(log) {
        log$run()
        log$tasks[[1L]]$outcome <- list(status = "ok", value = list(value = list(table = data.frame(Entry = "P00001")),
            last_condition = NULL, rows = list(), error = NULL))
        log$tasks[[1L]]$alive <- FALSE
    }
    log <- k418Setup(pending = TRUE)
    end_stage_one(log)
    log$current <- FALSE
    log$wait(10)
    expect_length(log$prepares, 1L)
    expect_length(log$launched, 1L)
    expect_length(log$finishes, 0L)
    expect_length(log$notice("enrichment_stale"), 1L)
    expect_identical(log$enabled, 1L)
    expect_false(log$state$active)
    # A project loaded meanwhile (another manager).
    log <- k418Setup(pending = TRUE)
    end_stage_one(log)
    log$workflow$state_manager <- "another project"
    log$wait(10)
    expect_length(log$prepares, 1L)
    expect_length(log$notice("enrichment_stale"), 1L)
    expect_length(log$finishes, 0L)
    # A mapping saved meanwhile: the second Prepare refuses with the classed condition, shown as the stale notice.
    log <- k418Setup(pending = TRUE, mapping_changed = TRUE)
    end_stage_one(log)
    log$wait(10)
    expect_length(log$prepares, 2L)
    stale <- log$notice("enrichment_stale")
    expect_length(stale, 1L)
    expect_match(stale[[1L]]$text, "reference mapping changed while it was running", fixed = TRUE)
    expect_length(Filter(function(note) identical(note$type, "error"), log$notes), 0L)
    expect_length(log$finishes, 0L)
    expect_identical(log$enabled, 1L)
})

test_that("KIT-418: a launcher that fails inside the start setup is the existing error notice, and Run is enabled", {
    log <- k418Setup()
    testthat::local_mocked_bindings(omicEnrichProgressOpen = function(session) stop("progress window failed"))
    log$run()
    errors <- Filter(function(note) identical(note$type, "error"), log$notes)
    expect_length(errors, 1L)
    expect_match(errors[[1L]]$text, "progress window failed", fixed = TRUE)
    expect_false(log$state$active)
    expect_identical(log$enabled, 1L)
})

test_that("KIT-418 (file move): a result file that cannot be written fails the run before anything is saved", {
    from <- withr::local_tempdir()
    to <- withr::local_tempdir()
    writeLines("a", file.path(from, "up.tsv"))
    writeLines("b", file.path(from, "down.tsv"))
    expect_identical(sort(enrichmentMoveOutputs(from, to)), c("down.tsv", "up.tsv"))
    expect_identical(readLines(file.path(to, "up.tsv")), "a")
    # A target that cannot be written whoever runs the test: its folder is a regular file.
    dir.create(file.path(from, "sub"))
    writeLines("c", file.path(from, "sub", "plot.tsv"))
    writeLines("x", file.path(to, "sub"))
    expect_error(enrichmentMoveOutputs(from, to), "could not be written to the pathway folder (sub/plot.tsv)", fixed = TRUE)
})

test_that("KIT-418 (5): a late result after Cancel is ignored", {
    log <- k418Setup()
    log$run()
    log$cancel()
    # The cancelled child's end still reaches the task's promise: nothing is saved and nothing is shown again.
    shown <- length(log$notes)
    log$tasks[[1L]]$outcome <- list(status = "ok", value = list(value = "late", conditions = list(), error = NULL))
    log$tasks[[1L]]$alive <- FALSE
    deadline <- Sys.time() + 2
    while (Sys.time() < deadline) { later::run_now(0.1); log$session$flushReact() }
    expect_length(log$finishes, 0L)
    expect_length(log$notes, shown)
    expect_false(shiny::isolate(log$tab$analysis_complete))
})

test_that("KIT-418 (6): a second Run click while a task runs starts nothing", {
    log <- k418Setup()
    log$run()
    log$run()
    expect_length(log$launched, 1L)
    expect_length(log$prepares, 1L)
    expect_identical(log$disabled, 1L)
})

test_that("KIT-418 (7): the DA changed while the task ran: the result is discarded with one notice", {
    log <- k418Setup()
    log$run()
    private <- log$launched[[1L]]$args$pathway_dir
    writeLines("x", file.path(private, "out.tsv"))
    log$current <- FALSE
    log$tasks[[1L]]$alive <- FALSE
    log$wait(10)
    expect_length(log$finishes, 0L)
    expect_false(dir.exists(private))
    expect_identical(list.files(log$pathway), character())
    stale <- log$notice("enrichment_stale")
    expect_length(stale, 1L)
    expect_match(stale[[1L]]$text, "changed while it was running. No results were saved.", fixed = TRUE)
    expect_identical(log$enabled, 1L)
    # The tab's manifest replaced while the task ran is the same refusal.
    log2 <- k418Setup()
    log2$run()
    shiny::isolate(log2$tab$da_results_data <- list(source = "other", results = list()))
    log2$tasks[[1L]]$alive <- FALSE
    log2$wait(10)
    expect_length(log2$finishes, 0L)
    expect_length(log2$notice("enrichment_stale"), 1L)
})

test_that("KIT-418 (8): the end, driven through the real promise and a real reactive bus, saves, moves files and finishes the tab", {
    log <- k418Setup()
    log$run()
    private <- log$launched[[1L]]$args$pathway_dir
    writeLines("x", file.path(private, "plot.html"))
    log$tasks[[1L]]$alive <- FALSE
    log$wait(10)
    expect_length(log$finishes, 1L)
    expect_identical(log$finishes[[1L]]$files, "plot.html") # moved before the state work, as phase B starts
    expect_true(shiny::isolate(log$tab$analysis_complete))
    expect_identical(log$ran, 1L)
    expect_length(Filter(function(note) grepl("Enrichment finished for all", note$text, fixed = TRUE), log$notes), 1L)
    expect_false(dir.exists(private))
    expect_identical(log$enabled, 1L)
    expect_identical(log$progress_closed, 1L)
    expect_false(log$state$active)
    expect_identical(shiny::isolate(log$tab$current_s4_object), "held")
    expect_identical(shiny::isolate(log$workflow$tab_status$enrichment), "complete")
})

test_that("KIT-418 (9): a child that cannot start runs the kernel in process, with no Cancel", {
    log <- k418Setup()
    withr::local_options(multischolar.background_launcher = function(code, args) stop("no process available"))
    log$run()
    expect_length(log$finishes, 1L)
    expect_identical(log$finishes[[1L]]$replay(), "in-process kernel")
    last <- log$notice("enrichment_working")
    expect_false(grepl("enrichment_cancel", last[[length(last)]]$text, fixed = TRUE))
    expect_true(shiny::isolate(log$tab$analysis_complete))
    expect_identical(log$enabled, 1L)
    expect_false(log$state$active)
})

test_that("KIT-418 (10): a child that ended with an error gives the existing error notice, saves nothing, enables Run", {
    log <- k418Setup()
    log$run()
    log$tasks[[1L]]$outcome <- list(status = "error", message = "kernel exploded")
    log$tasks[[1L]]$alive <- FALSE
    log$wait(10)
    errors <- Filter(function(note) identical(note$type, "error"), log$notes)
    expect_length(errors, 1L)
    expect_match(errors[[1L]]$text, "Error in enrichment analysis: kernel exploded", fixed = TRUE)
    expect_false(shiny::isolate(log$tab$analysis_complete))
    expect_identical(log$enabled, 1L)
    expect_false(log$state$active)
})

test_that("KIT-418: the session ending during a run kills the child and removes its folders", {
    log <- k418Setup()
    log$run()
    private <- log$launched[[1L]]$args$pathway_dir
    log$session$close()
    expect_identical(log$tasks[[1L]]$cancels, 1L)
    expect_false(dir.exists(private))
    expect_identical(log$tasks[[1L]]$cleanups, 1L)
})

# --- the process boundary ----------------------------------------------------------------------------------------------

k418Walk <- function(x, found = character(), sentinel = NULL, where = "args") {
    if (is.environment(x) || isS4(x) || is.function(x) || typeof(x) == "externalptr" ||
        inherits(x, c("reactivevalues", "reactiveExpr", "R6"))) found <- c(found, where)
    if (!is.null(sentinel) && is.character(x) && any(grepl(sentinel, x, fixed = TRUE))) found <- c(found, paste0(where, " (key)"))
    for (name in names(attributes(x))) found <- k418Walk(attr(x, name), found, sentinel, paste0(where, "@", name))
    if (is.list(x)) for (i in seq_along(x)) found <- k418Walk(x[[i]], found, sentinel, paste0(where, "[[", i, "]]"))
    found
}

#' Tables as the DA read produces them: `readr::read_tsv` output, which carries the external pointer `problems`.
k418ReadrTables <- function() {
    file <- withr::local_tempfile(fileext = ".tsv", .local_envir = parent.frame())
    writeLines(c("Protein.Ids\tgene_name\tfdr_qvalue\tfdr_value_bh_adjustment\treference_accession_used",
        "P00001\tG1\t0.01\t0.02\tR00001", "P00002\tG2\t0.2\t0.3\tR00002"), file)
    tables <- list(c1 = suppressMessages(readr::read_tsv(file, show_col_types = FALSE)))
    attr(tables, "significance_column") <- "fdr_value_bh_adjustment"
    tables
}

test_that("KIT-418 (boundary): the arguments are plain data, key-free, and rebuild identical, attributes included", {
    withr::local_envvar(STRING_API_KEY = "k418-sentinel-key")
    tables <- k418ReadrTables()
    expect_true(typeof(attr(tables$c1, "problems")) == "externalptr" || !is.null(attr(tables$c1, "problems")))
    da_results <- methods::new("da_results_for_enrichment", contrasts = tibble::tibble(contrasts = "c1"),
        da_data = tables, design_matrix = data.frame(Run = c("S1", "S2")))
    arguments <- enrichmentKernelArguments(list(da_results = da_results, taxon_id = 999999, up_cutoff = 0, down_cutoff = 0,
        q_cutoff = 0.05, pathway_dir = "/p", go_annotations = data.frame(Entry = "P00001"), exclude_iea = FALSE,
        protein_id_column = "Protein.Ids", contrast_names = "c1", correction_method = "gSCS", go_propagation = "none"))
    plain <- enrichmentPlainKernelArguments(arguments)
    expect_identical(k418Walk(plain, sentinel = "k418-sentinel-key"), character())
    expect_false("api_key" %in% names(plain))
    sent <- unserialize(serialize(plain, NULL))
    rebuilt <- enrichmentRebuildKernelArguments(sent)
    expect_s4_class(rebuilt$da_results, "da_results_for_enrichment")
    expect_identical(attr(rebuilt$da_results@da_data, "significance_column"), "fdr_value_bh_adjustment")
    expect_identical(daEnrichmentColumn(rebuilt$da_results@da_data), "fdr_value_bh_adjustment")
    strip <- function(x) {
        for (i in seq_along(x@da_data)) attr(x@da_data[[i]], "problems") <- NULL
        x
    }
    for (name in setdiff(names(arguments), "da_results")) expect_identical(rebuilt[[name]], arguments[[name]], info = name)
    expect_identical(rebuilt$da_results, strip(arguments$da_results))
    expect_true("reference_accession_used" %in% names(rebuilt$da_results@da_data$c1))
    expect_identical(names(rebuilt), names(arguments))
})

test_that("KIT-418 (boundary): the kernel body binds its arguments to names, so a failure's stack prints no table", {
    seen <- NULL
    testthat::local_mocked_bindings(processEnrichments = function(...) {
        seen <<- paste(deparse(sys.calls()), collapse = " ")
        stop("kernel failed")
    })
    plain <- enrichmentPlainKernelArguments(enrichmentKernelArguments(list(da_results = k418Results(), taxon_id = 9606,
        up_cutoff = 0, down_cutoff = 0, q_cutoff = 0.05, pathway_dir = "/p", go_annotations = data.frame(Entry = "P00001"),
        exclude_iea = FALSE, protein_id_column = "Protein.Ids", contrast_names = "c1", correction_method = "gSCS")))
    body <- enrichmentKernelBody(plain)
    expect_identical(body$error$message, "kernel failed")
    expect_match(seen, "arguments[[\"da_results\"]]", fixed = TRUE)
    expect_false(grepl(paste0("P0000", 2), seen, fixed = TRUE))
    expect_identical(conditionMessage(tryCatch(workflowEnrichmentKernelReplay(list(status = "ok", value = body))(),
        error = function(e) e)), "kernel failed")
    expect_match(conditionMessage(tryCatch(workflowEnrichmentKernelReplay(list(status = "crashed", message = "gone"))(),
        error = function(e) e)), "gone", fixed = TRUE)
})

# --- parity of the split with the in-process run (a real project, the child's body in process) -----------------------

k418Offline <- function(env = parent.frame()) {
    withr::local_envvar(http_proxy = "http://127.0.0.1:9", https_proxy = "http://127.0.0.1:9", no_proxy = "",
        MULTISCHOLAR_TEST_MODE = "false", .local_envir = env)
    withr::local_options(multischolar.test_mode = FALSE, .local_envir = env)
}

#' One proteomics project on the clusterProfiler route (taxon 999999): the DA fitted and published, ready for
#' `runWorkflowEnrichment`. The state owner is closed when the calling test ends.
k418Project <- function(root, env = parent.frame()) {
    roles <- goPropReadTsv("t7-fixture-entries.tsv")
    annotations <- goPropAnnotate(goPropReadTsv("t7-annotation-ecoli.tsv"), withr::local_tempdir(.local_envir = env))
    paths <- goPropPaths(root)
    for (p in paths) dir.create(p, recursive = TRUE, showWarnings = FALSE)
    saveRDS(annotations, file.path(paths$source_dir, "uniprot_dat_cln.RDS"))
    manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "k418-project", "DIA"),
        WorkflowState$new(audit_enabled = FALSE))
    withr::defer(closeDIAStateAdapter(manager), envir = env)
    manager$.context$reference_states <- TRUE
    manager$setWorkflowType("DIA")
    entries <- sort(roles$entry)
    design <- data.frame(Run = paste0("S", 1:6), group = rep(c("A", "B"), each = 3L),
        batch = rep(c("b1", "b2", "b3"), times = 2L), stringsAsFactors = FALSE)
    quant <- goPropQuant(entries, roles$entry[roles$role == "p_term"], roles$entry[roles$role == "d_term"])
    object <- methods::new("ProteinQuantitativeData", protein_quant_table = quant, design_matrix = design,
        sample_id = "Run", group_id = "group", protein_id_column = "uniprot_acc",
        protein_id_table = data.frame(uniprot_acc = entries, stringsAsFactors = FALSE),
        args = list(globalParameters = list(workflow_type = "DIA", use_limpa = FALSE, report_template = "DIA_report"),
            deAnalysisParameters = list(formula_string = "~ 0 + group")))
    setDIAStepProvenance(manager, "design_builder")
    manager$saveState("correlation_filtered", object, list(), "fixture")
    manager$.context$experiment_paths <- paths
    contrasts <- data.frame(contrasts = "groupB-groupA", full_format = "B_vs_A=groupB-groupA",
        friendly_names = "B_vs_A", stringsAsFactors = FALSE)
    workflow <- list2env(list(state_manager = manager, contrasts_tbl = contrasts, tab_status = list(),
        qc_params = list(protein_qc = list()), config_list = list()))
    manifest <- NULL
    utils::capture.output(suppressMessages(withDIAStateScope(manager, function() {
        da_data <- new.env(parent = emptyenv())
        da_data$current_s4_object <- getDIAStateReference(manager)
        da_data$contrasts_available <- contrasts$contrasts
        manifest <<- runDIAReferenceDaAnalysis(list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05,
            treat_lfc_cutoff = 0), da_data, workflow, paths, contrasts = contrasts, publish = FALSE)
        produceDIADaPublication(manager, manifest, annotations, 0.05,
            paths[c("da_output_dir", "publication_graphs_dir")], save_assets = FALSE)
    })))
    list(manager = manager, workflow = workflow, manifest = manifest, paths = paths, root = root,
        parameters = list(selected_contrast = "B_vs_A", organism_taxid = "999999", up_cutoff = 0, down_cutoff = 0,
            q_cutoff = 0.05, correction_method = "gSCS", enable_organism_filter = FALSE))
}

#' The rows of the analysis record's `external_resources`, without their times.
k418Rows <- function(project) lapply(project$manager$.context$snapshot$external_resources,
    function(row) row[setdiff(names(row), "query_date")])

#' One run of `kernel` on a fresh project: in process (`split = FALSE`), or split: `Prepare`, the child's body on the
#' plain arguments through a serialisation round trip, and `Finish` on its replay. Returns what the run returned, the
#' error, the kernel's received arguments, the notices, the rows and the project.
k418Run <- function(kernel, split, env = parent.frame(), builder = k418Project, stage1 = FALSE) {
    force(kernel) # the kernel captures the real `processEnrichments` before the split run mocks it
    k418Offline(env)
    project <- builder(withr::local_tempdir(.local_envir = env), env)
    received <- NULL
    recorder <- function(...) {
        received <<- list(...)
        kernel(...)
    }
    notes <- character()
    notify <- function(message, type, duration) notes <<- c(notes, message)
    run <- NULL
    error <- NULL
    utils::capture.output(suppressMessages(tryCatch(withDIAStateScope(project$manager, function() {
        if (!split) {
            run <<- runWorkflowEnrichment(project$workflow, omicGuiConfig("proteomics")$enrichment, project$manifest,
                project$parameters, project$paths, process_fn = recorder, notify = notify)
        } else {
            context <- workflowEnrichmentPrepare(project$workflow, omicGuiConfig("proteomics")$enrichment, project$manifest,
                project$parameters, project$paths, notify = notify, defer_fetch = stage1)
            if (stage1) {
                # Stage 1 through the real Prepare: the pending fetch, the child's body on plain arguments, the replay,
                # then Prepare again with the replay.
                expect_s3_class(context, "workflow_enrichment_pending_fetch")
                expect_identical(k418Walk(context$args), character())
                body <- unserialize(serialize(match.fun(context$body)(unserialize(serialize(context$args, NULL))), NULL))
                fetch <- workflowEnrichmentPendingReplay(context, list(status = "ok", value = body))
                context <- workflowEnrichmentPrepare(project$workflow, omicGuiConfig("proteomics")$enrichment,
                    project$manifest, project$parameters, project$paths, notify = notify, fetch = fetch)
            }
            private <- file.path(project$root, "results", "enrichment_task_test")
            dir.create(private)
            arguments <- enrichmentKernelArguments(context$run_arguments)
            arguments$pathway_dir <- private
            plain <- unserialize(serialize(enrichmentPlainKernelArguments(arguments), NULL))
            expect_identical(k418Walk(plain), character()) # the real arguments are plain data
            body <- testthat::with_mocked_bindings(enrichmentKernelBody(plain), processEnrichments = recorder)
            collected <- list(status = "ok", value = unserialize(serialize(body, NULL)))
            enrichmentMoveOutputs(private, context$directories$pathwayDir)
            run <<- workflowEnrichmentFinish(context, workflowEnrichmentKernelReplay(collected))
        }
    }), error = function(e) error <<- e)))
    list(run = run, error = error, received = received, notes = notes, rows = k418Rows(project), project = project)
}

k418Real <- function() {
    real <- processEnrichments
    function(...) real(...)
}

#' The declared values of a run without `results`: those are the DA tables' entity ids, which differ between two projects.
k418Declared <- function(run) run$run$parameters[setdiff(names(run$run$parameters), "results")]

#' What the run's results show: the result tables, the plot inputs and the pathway files (`goPropRunEvidence`).
k418Evidence <- function(run) goPropRunEvidence(run$run$results, run$run$pathway_dir)

#' The real kernel, after signalling the lists the kernel reports by `signalCondition` (KIT-215, KIT-429).
k418SignallingKernel <- function() {
    real <- processEnrichments
    function(...) {
        signalEnrichmentListStatus("small_list", "clusterprofiler", "groupB-groupA", "up", list_size = 3L)
        signalEnrichmentListStatus("no_go_annotation", "clusterprofiler", "groupB-groupA", "down", list_size = 7L)
        real(...)
    }
}

k418FailingKernel <- function() {
    function(...) {
        signalCondition(structure(class = c("multischolar_enrichment_service_failure", "condition"),
            list(message = "g:Profiler did not answer after 3 attempts: no route", call = NULL)))
        NULL
    }
}

#' The received arguments, comparable: the pathway folder aside, and readr's external pointer dropped.
k418Comparable <- function(received) {
    received$pathway_dir <- NULL
    for (i in seq_along(received$da_results@da_data)) attr(received$da_results@da_data[[i]], "problems") <- NULL
    received
}

test_that("KIT-418 (parity): the plain run is the in-process run: results, declared values, rows, notices, arguments", {
    direct <- k418Run(k418Real(), split = FALSE)
    split <- k418Run(k418Real(), split = TRUE)
    expect_null(direct$error)
    expect_null(split$error)
    expect_identical(split$run$service, direct$run$service)
    expect_identical(k418Declared(split), k418Declared(direct))
    expect_identical(k418Evidence(split), k418Evidence(direct))
    expect_identical(split$run$not_tested, direct$run$not_tested)
    expect_identical(split$run$no_list, direct$run$no_list)
    expect_identical(split$run$small_list, direct$run$small_list)
    expect_identical(split$run$saved$saved, direct$run$saved$saved)
    expect_identical(split$notes, direct$notes)
    expect_identical(split$rows, direct$rows)
    expect_gt(length(direct$rows), 0L)
    expect_identical(k418Comparable(split$received), k418Comparable(direct$received))
    expect_identical(sort(list.files(split$project$paths$pathway_dir)), sort(list.files(direct$project$paths$pathway_dir)))
})

test_that("KIT-432 K432-10 (parity): the in-process run and the split run give the same coverage shares, flag and notice text", {
    direct <- k418Run(k418Real(), split = FALSE)
    split <- k418Run(k418Real(), split = TRUE)
    expect_null(direct$error)
    expect_null(split$error)
    coverage <- attr(direct$run$results, "coverage")
    expect_false(is.null(coverage)) # base: the kernel returns no coverage attribute
    expect_identical(attr(split$run$results, "coverage"), coverage)
    expect_false(coverage$warn)
    expect_identical(enrichmentCoverageNotices(attr(split$run$results, "coverage")), enrichmentCoverageNotices(coverage))
})

test_that("KIT-418 (parity): the lists the kernel signals (not tested, small, no list) come out the same", {
    direct <- k418Run(k418SignallingKernel(), split = FALSE)
    split <- k418Run(k418SignallingKernel(), split = TRUE)
    expect_null(direct$error)
    expect_null(split$error)
    expect_gt(NROW(direct$run$small_list), 0L)
    expect_gt(NROW(direct$run$not_tested), 0L)
    expect_identical(split$run$small_list, direct$run$small_list) # KIT-429
    expect_identical(split$run$not_tested, direct$run$not_tested)
    expect_identical(split$run$no_list, direct$run$no_list)
    expect_identical(split$notes, direct$notes)
    expect_identical(split$rows, direct$rows)
    expect_identical(k418Declared(split), k418Declared(direct))
    expect_identical(k418Evidence(split), k418Evidence(direct))
})

test_that("KIT-418 (parity): a service failure aborts the same way, with no product and no service rows", {
    direct <- k418Run(k418FailingKernel(), split = FALSE)
    split <- k418Run(k418FailingKernel(), split = TRUE)
    expect_s3_class(direct$error, "workflow_enrichment_service")
    expect_identical(class(split$error), class(direct$error))
    expect_identical(conditionMessage(split$error), conditionMessage(direct$error))
    expect_match(conditionMessage(split$error), "The enrichment service did not answer, so nothing was saved.", fixed = TRUE)
    expect_null(split$run)
    expect_identical(split$rows, direct$rows)
    expect_null(goPropProduct(split$project$manager))
    expect_null(goPropProduct(direct$project$manager))
})

test_that("KIT-418 (parity): a kernel error crosses with its class and message", {
    kernel <- function(...) stop(structure(class = c("k418_error", "error", "condition"),
        list(message = "kernel refused", call = NULL)))
    direct <- k418Run(kernel, split = FALSE)
    split <- k418Run(kernel, split = TRUE)
    expect_s3_class(direct$error, "k418_error")
    expect_identical(class(split$error), class(direct$error))
    expect_identical(conditionMessage(split$error), conditionMessage(direct$error))
    expect_identical(split$rows, direct$rows)
})

# --- stage 1: the supplied reference's annotation fetch ---------------------------------------------------------------

k418Record <- function(supplied = "TRUE", sha = "abc123") data.frame(
    field = c("reference_supplied", "mapping_sha256", "reference", "uniprot_upid", "uniprot_taxon"),
    value = c(supplied, sha, "ref", "supplied", "9606"), stringsAsFactors = FALSE)

k418Mapping <- function() data.frame(reference_accession_used = c("P00001", "P00002", NA), stringsAsFactors = FALSE)

test_that("KIT-418 (stage 1): a fetch goes to a child only for a supplied reference and a cache miss", {
    dir <- withr::local_tempdir()
    pending <- workflowEnrichmentPendingFetch(list(mapping = k418Mapping(), record = k418Record()), dir)
    expect_s3_class(pending, "workflow_enrichment_pending_fetch")
    expect_identical(pending$body, "enrichmentFetchBody")
    expect_identical(pending$replay, "workflowEnrichmentFetchReplay") # I418-05
    expect_named(pending$args, c("mapping", "record", "project_dir"))
    expect_identical(k418Walk(pending$args), character())
    expect_null(workflowEnrichmentPendingFetch(list(mapping = k418Mapping(), record = k418Record("FALSE")), dir))
    cache <- referenceAnnotationCacheDir(c(mapping_sha256 = "abc123"), dir)
    dir.create(cache, recursive = TRUE)
    cached <- data.frame(Entry = c("P00001", "P00002"))
    # KIT-444: the table carries the organism term the package writes (`UNIPROT_ORGANISM_TERM`); without it the cache is
    # the earlier `organism_id` query's and is fetched again (the next row).
    unmarked <- cached
    attr(cached, "organism_term") <- UNIPROT_ORGANISM_TERM
    saveRDS(cached, file.path(cache, "uniprot_annotations.RDS"))
    expect_null(workflowEnrichmentPendingFetch(list(mapping = k418Mapping(), record = k418Record()), dir))
    saveRDS(unmarked, file.path(cache, "uniprot_annotations.RDS"))
    expect_s3_class(workflowEnrichmentPendingFetch(list(mapping = k418Mapping(), record = k418Record()), dir),
        "workflow_enrichment_pending_fetch")
})

k418Condition <- function(class, ...) structure(class = c(class, "warning", "condition"), list(message = "m", call = NULL, ...))

test_that("KIT-418 (stage 1): the split fetch gives the same table, rows, condition and error as the in-process fetch", {
    outcomes <- list(
        success = function(record) {
            record(NA_character_, "header", "annotated 2 of 2")
            data.frame(Entry = c("P00001", "P00002"), gene_names = c("G1", "G2"), stringsAsFactors = FALSE)
        },
        empty = function(record) {
            record(NA_character_, "failed", "annotation failed: UniProt could not be reached")
            warning(k418Condition("prot_annotation_uniprot_empty", reason = "request_failed", requested = 2L,
                detail = "Could not resolve host", statuses = integer(0)))
            createEmptyUniprotTable()
        },
        failed = function(record) {
            record(NA_character_, "failed", "annotation failed after retrieval")
            stop(markUniprotRecorded(simpleError("boom"), "processing_failed", list(detail = "boom")))
        })
    run <- function(outcome, split) {
        rows <- list()
        seen <- NULL
        testthat::local_mocked_bindings(
            getDIAActiveManager = function() "owner",
            usesDIAReferenceStates = function(manager) TRUE,
            recordWorkflowExternalResource = function(manager, service, release, release_kind, query_date = Sys.time(),
                query_summary = NULL, ...) {
                rows[[length(rows) + 1L]] <<- list(release = release, kind = release_kind, summary = query_summary)
                invisible(NULL)
            },
            getUniprotAnnotations = function(...) outcome(recordUniprotOutcome))
        fetch <- NULL
        if (split) {
            body <- suppressWarnings(enrichmentFetchBody(list(mapping = k418Mapping(), record = k418Record(),
                project_dir = withr::local_tempdir())))
            expect_length(rows, 0L)
            fetch <- workflowEnrichmentFetchReplay(list(status = "ok", value = unserialize(serialize(body, NULL))))
        }
        value <- tryCatch(withCallingHandlers(
            if (split) fetch() else referenceAnnotationTable(k418Mapping(), k418Record(), project_dir = withr::local_tempdir()),
            prot_annotation_uniprot_empty = function(w) seen <<- class(w), prot_annotation_uniprot_incomplete = function(w) seen <<- class(w)),
            error = function(e) e)
        list(value = value, rows = rows, seen = seen)
    }
    for (name in names(outcomes)) {
        direct <- suppressWarnings(run(outcomes[[name]], FALSE))
        split <- suppressWarnings(run(outcomes[[name]], TRUE))
        expect_identical(split$rows, direct$rows, info = name)
        expect_identical(split$seen, direct$seen, info = name)
        if (inherits(direct$value, "error")) {
            expect_identical(class(split$value), class(direct$value), info = name)
            expect_identical(conditionMessage(split$value), conditionMessage(direct$value), info = name)
        } else {
            expect_identical(split$value$table, direct$value$table, info = name)
            expect_identical(split$value$source, direct$value$source, info = name)
        }
    }
    crashed <- tryCatch(suppressWarnings(workflowEnrichmentFetchReplay(list(status = "crashed", message = "gone"))()),
        error = function(e) e)
    expect_s3_class(crashed, "prot_annotation_uniprot_recorded")
})

# --- the helper over real child processes, driven through the Enrichment Run -------------------------------------------

k418RealLauncher <- function(code, env = parent.frame()) {
    started <- new.env(parent = emptyenv())
    withr::local_options(multischolar.background_launcher = function(unused, args) {
        started$task <- backgroundTaskStart(code, args)
        started$task
    }, .local_envir = env)
    started
}

test_that("KIT-418 lifecycle: a real child finishes, errors and is killed, each leaving the tab as stated", {
    skip_on_cran()
    # Finishes: the replayed outcome reaches Finish and the tab is complete.
    log <- k418Setup()
    started <- k418RealLauncher("list(value = 'kernel', conditions = list(), error = NULL)")
    log$run()
    log$wait(60)
    expect_length(log$finishes, 1L)
    expect_true(shiny::isolate(log$tab$analysis_complete))
    expect_false(dir.exists(started$task$dir))
    expect_identical(log$enabled, 1L)
    # Errors: the existing error notice, nothing saved.
    log <- k418Setup()
    started <- k418RealLauncher("stop('child boom')")
    log$run()
    log$wait(60)
    expect_length(Filter(function(note) grepl("Error in enrichment analysis: child boom", note$text, fixed = TRUE), log$notes), 1L)
    expect_false(shiny::isolate(log$tab$analysis_complete))
    expect_false(dir.exists(started$task$dir))
    expect_identical(log$enabled, 1L)
    # Killed by Cancel: the process ends, its folders go, nothing is saved.
    log <- k418Setup()
    started <- k418RealLauncher("Sys.sleep(120)")
    log$run()
    private <- started$task$dir
    expect_true(started$task$is_alive())
    log$cancel()
    deadline <- Sys.time() + 20
    while (started$task$is_alive() && Sys.time() < deadline) Sys.sleep(0.05)
    expect_false(started$task$is_alive())
    expect_false(dir.exists(private))
    expect_length(log$finishes, 0L)
    expect_length(log$notice("enrichment_cancelled"), 1L)
    expect_identical(log$enabled, 1L)
})

# --- stage 1 through the real Prepare, on a supplied reference ------------------------------------------------------------

#' A project whose stored reference mapping is a supplied one (the annotation is fetched once, cached under the
#' mapping's SHA-256), on the reference identifiers. The fetch is `directUniprotDownload`, replaced by a stub that
#' records one UniProt row and signals the incomplete-answer warning (KIT-175), so that the annotation outcome and its
#' notice are part of the comparison.
k418RefProject <- function(root, env = parent.frame()) {
    withr::local_options(MultiScholaR.reference_mapping = TRUE, .local_envir = env)
    raw <- goPropReadTsv("t7-annotation-ecoli.tsv")
    testthat::local_mocked_bindings(directUniprotDownload = function(input_tbl, output_path, taxon_id, ..., label = NULL) {
        recordUniprotOutcome(NA_character_, "failed", paste("annotation incomplete: 1 of 2 requests failed", label))
        warning(structure(class = c("prot_annotation_uniprot_incomplete", "warning", "condition"),
            list(message = "m", call = NULL, reason = "request_failed", requests_total = 2L, requests_failed = 1L,
                statuses = c(429L, 503L))))
        raw[raw$Entry %in% input_tbl$Protein.Ids, , drop = FALSE]
    }, .env = env)
    roles <- goPropReadTsv("t7-fixture-entries.tsv")
    entries <- sort(roles$entry)
    strain <- sprintf("WP_%06d.1", seq_along(entries))
    to_strain <- stats::setNames(strain, entries)
    paths <- goPropPaths(root)
    for (p in paths) dir.create(p, recursive = TRUE, showWarnings = FALSE)
    manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "k418-ref", "DIA"), WorkflowState$new(audit_enabled = FALSE))
    withr::defer(closeDIAStateAdapter(manager), envir = env)
    manager$.context$reference_states <- TRUE
    manager$setWorkflowType("DIA")
    design <- data.frame(Run = paste0("S", 1:6), group = rep(c("A", "B"), each = 3L), stringsAsFactors = FALSE)
    quant <- goPropQuant(strain, to_strain[roles$entry[roles$role == "p_term"]], to_strain[roles$entry[roles$role == "d_term"]])
    object <- methods::new("ProteinQuantitativeData", protein_quant_table = quant, design_matrix = design,
        sample_id = "Run", group_id = "group", protein_id_column = "uniprot_acc",
        protein_id_table = data.frame(uniprot_acc = strain, stringsAsFactors = FALSE),
        args = list(globalParameters = list(workflow_type = "DIA", use_limpa = FALSE, report_template = "DIA_report"),
            deAnalysisParameters = list(formula_string = "~ 0 + group")))
    setDIAStepProvenance(manager, "design_builder")
    manager$saveState("correlation_filtered", object, list(), "fixture")
    manager$.context$experiment_paths <- paths
    mapping <- data.frame(strain_accession = strain, entity_id = strain, reference_accession = entries,
        reference_accession_used = entries, map_status = "one_to_one", stringsAsFactors = FALSE)
    record <- data.frame(field = c("reference", "reference_supplied", "uniprot_upid", "uniprot_taxon", "mapping_sha256"),
        value = c("My K-12", "TRUE", "supplied", "83333", canonicalReferenceMappingSha256(mapping)), stringsAsFactors = FALSE)
    withDIAStateScope(manager, function() {
        saveWorkflowOwnedValue(mapping, "reference_mapping", manager)
        saveWorkflowOwnedValue(record, "reference_mapping_record", manager)
    })
    contrasts <- data.frame(contrasts = "groupB-groupA", full_format = "B_vs_A=groupB-groupA",
        friendly_names = "B_vs_A", stringsAsFactors = FALSE)
    workflow <- list2env(list(state_manager = manager, contrasts_tbl = contrasts, tab_status = list(),
        qc_params = list(protein_qc = list()), config_list = list()))
    manifest <- NULL
    utils::capture.output(suppressMessages(withDIAStateScope(manager, function() {
        da_data <- new.env(parent = emptyenv())
        da_data$current_s4_object <- getDIAStateReference(manager)
        da_data$contrasts_available <- contrasts$contrasts
        manifest <<- runDIAReferenceDaAnalysis(list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05,
            treat_lfc_cutoff = 0), da_data, workflow, paths, contrasts = contrasts, publish = FALSE)
        produceDIADaPublication(manager, manifest, createEmptyUniprotTable(), 0.05,
            paths[c("da_output_dir", "publication_graphs_dir")], save_assets = FALSE)
    })))
    list(manager = manager, workflow = workflow, manifest = manifest, paths = paths, root = root, mapping = mapping,
        record = record, parameters = list(selected_contrast = "B_vs_A", organism_taxid = "999999", up_cutoff = 0,
            down_cutoff = 0, q_cutoff = 0.05, correction_method = "gSCS", enable_organism_filter = FALSE,
            id_source = "reference"))
}

test_that("KIT-418 (parity, stage 1): a supplied reference's fetch in a child gives the in-process run: table, outcome, rows, notices", {
    skip_if_not_installed("clusterProfiler")
    direct <- k418Run(k418Real(), split = FALSE, builder = k418RefProject)
    split <- k418Run(k418Real(), split = TRUE, builder = k418RefProject, stage1 = TRUE)
    expect_null(direct$error)
    expect_null(split$error)
    expect_identical(split$received$go_annotations, direct$received$go_annotations)
    expect_false(is.null(attr(direct$received$go_annotations, "annotation_outcome")))
    expect_identical(attr(split$received$go_annotations, "annotation_outcome"),
        attr(direct$received$go_annotations, "annotation_outcome"))
    expect_identical(split$notes, direct$notes)
    expect_gt(length(direct$notes), 0L) # the incomplete-annotation notice
    expect_identical(split$rows, direct$rows)
    expect_true(any(vapply(direct$rows, function(row) identical(row$service, "uniprot"), NA)))
    expect_identical(k418Declared(split), k418Declared(direct))
    expect_identical(k418Evidence(split), k418Evidence(direct))
    expect_identical(k418Comparable(split$received), k418Comparable(direct$received))
})

test_that("KIT-418 (stage 1): a mapping saved while the fetch ran is refused by the second Prepare", {
    skip_if_not_installed("clusterProfiler")
    k418Offline()
    project <- k418RefProject(withr::local_tempdir())
    config <- omicGuiConfig("proteomics")$enrichment
    result <- NULL
    utils::capture.output(suppressMessages(withDIAStateScope(project$manager, function() {
        pending <- workflowEnrichmentPrepare(project$workflow, config, project$manifest, project$parameters, project$paths,
            defer_fetch = TRUE)
        expect_s3_class(pending, "workflow_enrichment_pending_fetch")
        body <- unserialize(serialize(enrichmentFetchBody(pending$args), NULL))
        fetch <- workflowEnrichmentPendingReplay(pending, list(status = "ok", value = body))
        changed <- project$mapping
        changed$reference_accession_used[[1L]] <- changed$reference_accession_used[[2L]]
        saveWorkflowOwnedValue(changed, "reference_mapping", project$manager)
        result <<- tryCatch(workflowEnrichmentPrepare(project$workflow, config, project$manifest, project$parameters,
            project$paths, fetch = fetch), error = function(e) e)
    })))
    expect_s3_class(result, "workflow_enrichment_stale")
    expect_match(conditionMessage(result), "reference mapping changed while it was running", fixed = TRUE)
})
