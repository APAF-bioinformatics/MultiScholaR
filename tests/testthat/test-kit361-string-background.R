# KIT-361: the integration Enrichment tab's STRING query and pathway-table download as cancellable background tasks
# (R/utils_integration_enrichment_background.R). Mocked HTTP only: no live STRING call, no real key, nothing leaves the
# machine. The key used here is an invented sentinel string. Child processes started here run base-R bodies (the package
# is loaded by `load_all` in the test process, not installed for a child); the real body in a real child is exercised by
# tools/kit361-gate/lifecycle.R where the package is installed (Linux: run-tests `scripts`; Windows: its own workflow).

# The fixtures of the two existing integration test files, taken as they are (their top-level definitions only: no test
# of theirs runs here).
k361Borrow <- function(file, env = parent.frame()) {
    exprs <- parse(testthat::test_path(file))
    for (expr in exprs) {
        if (is.call(expr) && identical(expr[[1L]], as.name("<-"))) eval(expr, envir = env)
    }
    invisible(NULL)
}
k361Borrow("test-integration-enrichment.R")
k361Borrow("test-integration-enrichment-reference.R")

# The sentinel is built at run time and never stored in the test environment as one string: `serialize()` follows a closure's
# enclosing environment, and every closure made in this file would otherwise carry the sentinel with it.
k361Key <- function() paste(c("kit361-sentinel", "not-a-real-key", "Qm3x"), collapse = "-")

k361Contains <- function(x) length(grepRaw(k361Key(), serialize(x, NULL), fixed = TRUE)) > 0L


#' The files under `root` that hold the sentinel: raw bytes, and `.rds` files also decoded (they are gzip-compressed, so
#' a raw scan alone would miss a key inside them).
k361Scan <- function(root) {
    files <- list.files(root, recursive = TRUE, full.names = TRUE, all.files = TRUE)
    files <- files[file.exists(files) & !dir.exists(files)]
    hit <- vapply(files, function(path) {
        if (length(grepRaw(k361Key(), readBin(path, "raw", file.info(path)$size), fixed = TRUE))) return(TRUE)
        decoded <- if (grepl("\\.rds$", path)) tryCatch(readRDS(path), error = function(e) NULL)
        !is.null(decoded) && k361Contains(decoded)
    }, logical(1))
    files[hit]
}

# --- the body (no project) -----------------------------------------------------------------------------------------------

k361Args <- function(...) {
    args <- list(ranked = stringRanked(), species = 9606L, options = integrationStringOptions(poll_interval_seconds = 0),
        api_key = k361Key())
    changes <- list(...)
    args[names(changes)] <- changes
    args
}

test_that("KIT-361 (A361-04): the body returns the answer redacted, and a refusal as plain data with no key anywhere", {
    mock <- newStringMock(download_url = paste0(STRING_HOST, "/api/tsv/download?networkId=abc&api_key=", k361Key()),
        results_tsv = intEnrTerms)
    localNetworkFailure()
    httr2::local_mocked_responses(mock$handler)
    out <- integrationStringBackgroundBody(k361Args(), NULL)
    expect_identical(out$kind, "response")
    expect_identical(out$response$service, "STRING")
    expect_false(k361Contains(out))

    # A condition whose message and one atomic field carry the key, raised under a do.call that carries it, with a
    # warning and a message before it.
    testthat::local_mocked_bindings(integrationStringRankedEnrichment = function(ranked, api_key, species, options) {
        warning("the warning names ", api_key)
        message("the message names ", api_key)
        do.call(function(secret) stop(structure(class = c("integration_enrichment_service_timeout", "integration_enrichment_refused",
            "error", "condition"), list(message = paste("refused", secret), call = NULL, polls = 3L, last_status = secret,
            elapsed_seconds = 7))), list(secret = api_key))
    }, .package = "MultiScholaR")
    out <- integrationStringBackgroundBody(k361Args(), NULL)
    expect_identical(out$kind, "refused")
    expect_true("integration_enrichment_service_timeout" %in% out$class)
    expect_identical(out$fields$polls, 3L)
    expect_identical(out$fields$last_status, "[removed]")
    expect_match(out$message, "[removed]", fixed = TRUE)
    expect_length(out$warnings, 1L)
    expect_length(out$messages, 1L)
    expect_false(k361Contains(out))
    # The plain refusal is rebuilt in the main process as the refusal the synchronous route shows.
    rebuilt <- backgroundRebuildCondition(out)
    expect_s3_class(rebuilt, "integration_enrichment_service_timeout")
    expect_identical(rebuilt$polls, 3L)
})

test_that("KIT-361 (A361-04): a failure in the argument checks is also returned as plain data, never thrown", {
    out <- integrationStringBackgroundBody(list(api_key = k361Key()), NULL)
    expect_identical(out$kind, "refused")
    expect_false(k361Contains(out))
    # No key at all: the client's own refusal, as today.
    out <- integrationStringBackgroundBody(k361Args(api_key = ""), NULL)
    expect_true("integration_enrichment_key_missing" %in% out$class)
})

test_that("KIT-361: the download body gives the tables the synchronous call gives, or the refusal as plain data", {
    sets <- list(Glycolysis = sprintf("C%05d", 1:6), TCA = sprintf("C%05d", 7:12))
    links <- paste(unlist(lapply(seq_along(sets), function(i) sprintf("path:map%05d\tcpd:%s", i, sets[[i]]))), collapse = "\n")
    named <- paste(sprintf("hsa%05d\t%s", seq_along(sets), names(sets)), collapse = "\n")
    replies <- list("https://rest.kegg.jp/info/kegg" = "kegg   Kyoto Encyclopedia\n                 Release fixture, Nov 25\n",
        "https://rest.kegg.jp/link/compound/pathway" = paste0(links, "\n"),
        "https://rest.kegg.jp/list/pathway/hsa" = paste0(named, "\n"))
    fake <- function(url, timeout_seconds = 300) {
        if (is.null(replies[[url]])) stop("no network in this test: ", url)
        charToRaw(replies[[url]])
    }
    testthat::local_mocked_bindings(integrationEnrichmentDownload = fake, .package = "MultiScholaR")
    out <- integrationDownloadBackgroundBody(list(database = "kegg", organism = "hsa"), NULL)
    direct <- integrationDownloadKeggMapping("hsa", fake)
    expect_identical(out$kind, "mapping")
    out$mapping$downloaded_at <- direct$downloaded_at <- NULL
    expect_identical(out$mapping, direct)
    refused <- integrationDownloadBackgroundBody(list(database = "kegg", organism = "not valid"), NULL)
    expect_identical(refused$kind, "refused")
    expect_true("integration_enrichment_parameters_invalid" %in% refused$class)
})

# --- the key's route out of the main process ------------------------------------------------------------------------------

k361Session <- function() shiny::MockShinySession$new()

# A task built outside any launcher's frame, so that it holds nothing of the launcher's arguments.
k361PlainTask <- function() list(is_alive = function() TRUE)

test_that("KIT-361 (A361-03): the launch reads the key once, empties the field, and leaves it in no frame that is kept", {
    seen <- new.env()
    seen$calls <- 0L
    seen$emptied <- 0L
    testthat::local_mocked_bindings(updateTextInput = function(session, inputId, label = NULL, value = NULL, placeholder = NULL) {
        seen$emptied <- seen$emptied + 1L
        invisible(NULL)
    }, .package = "shiny")
    # A launcher that keeps nothing of its arguments in the task it returns.
    keeping_nothing <- function(code, args) {
        seen$calls <- seen$calls + 1L
        seen$code <- code
        seen$names <- names(args)
        seen$key_seen <- identical(args$api_key, k361Key())
        k361PlainTask()
    }
    captured <- list(ranked = stringRanked(), species = 9606L, options = integrationStringOptions())
    task <- integrationStringLaunch(keeping_nothing, captured, list(string_key = k361Key()), k361Session())
    expect_identical(seen$calls, 1L)
    expect_identical(seen$emptied, 1L)
    expect_identical(seen$code, INTEGRATION_STRING_BACKGROUND_CODE)
    expect_identical(seen$names, c("ranked", "species", "options", "api_key"))
    expect_true(seen$key_seen)
    expect_false(k361Contains(task))
    # The instrument can see a leak: a launcher whose task keeps its arguments holds the key.
    keeping <- function(code, args) list(is_alive = function() length(args))
    expect_true(k361Contains(integrationStringLaunch(keeping, captured, list(string_key = k361Key()), k361Session())))
    # No usable key: nothing is started and the field is still emptied.
    seen$calls <- 0L
    for (key in list(NULL, "", "   ", NA_character_)) {
        expect_null(integrationStringLaunch(keeping_nothing, captured, list(string_key = key), k361Session()))
    }
    expect_identical(seen$calls, 0L)
    # A launcher that throws gives the condition (no key in it), and the key is dropped.
    failing <- function(code, args) stop("the child could not start")
    failed <- integrationStringLaunch(failing, captured, list(string_key = k361Key()), k361Session())
    expect_s3_class(failed, "condition")
    expect_false(k361Contains(failed))
})

test_that("KIT-361: the child's environment never holds the key, and a scan of a real child's folder sees a planted key", {
    withr::local_envvar(STRING_API_KEY = k361Key())
    environment <- backgroundTaskEnvironment()
    expect_false("STRING_API_KEY" %in% names(environment))
    expect_false(any(grepl(k361Key(), environment, fixed = TRUE)))
    wait <- function(task) {
        deadline <- Sys.time() + 90
        while (task$is_alive() && Sys.time() < deadline) Sys.sleep(0.1)
        expect_false(task$is_alive())
    }
    # Positive control: a body that writes the key to the console and into its result is found by the scan, in the log
    # (raw) and in the result (gzip-compressed, found only by decoding).
    leaking <- backgroundTaskStart("cat(args$api_key, '\\n'); list(echo = args$api_key)", list(api_key = k361Key()))
    wait(leaking)
    found <- basename(k361Scan(leaking$dir))
    expect_true("child.log" %in% found)
    expect_true("result.rds" %in% found)
    expect_false(length(grepRaw(k361Key(), readBin(file.path(leaking$dir, "result.rds"), "raw", 1e6), fixed = TRUE)) > 0L)
    leaking$cleanup()
    # A body that keeps the key to itself leaves a clean folder (every file, stderr included).
    quiet <- backgroundTaskStart("list(n = nchar(args$api_key))", list(api_key = k361Key()))
    wait(quiet)
    expect_identical(quiet$collect()$value$n, nchar(k361Key()))
    expect_identical(k361Scan(quiet$dir), character())
    quiet$cleanup()
    expect_false(dir.exists(quiet$dir))
    # Killed in a long body: the child is gone, nothing holds the key, the folder goes at clean-up.
    sleeping <- backgroundTaskStart("Sys.sleep(120); 1", list(api_key = k361Key()))
    expect_true(sleeping$is_alive())
    sleeping$cancel()
    expect_false(sleeping$is_alive())
    expect_identical(sleeping$collect()$status, "cancelled")
    expect_identical(k361Scan(sleeping$dir), character())
    sleeping$cleanup()
    expect_false(dir.exists(sleeping$dir))
    # A crash (the process leaves with a status) is a crash outcome, with no key.
    crashing <- backgroundTaskStart("quit(save = 'no', status = 3L)", list(api_key = k361Key()))
    wait(crashing)
    outcome <- crashing$collect()
    expect_identical(outcome$status, "crashed")
    expect_false(k361Contains(outcome))
    expect_identical(k361Scan(crashing$dir), character())
    crashing$cleanup()
})

# --- the split run at the kernel: parity with the synchronous run ---------------------------------------------------------

k361Phases <- function(manager, request, mapping = NULL) {
    captured <- tryCatch(runIntegrationEnrichment(manager, request, api_key = NULL, mapping = mapping,
        query = integrationStringCapture), integration_string_captured = function(captured) captured)
    captured
}

k361Resources <- function(manager) {
    rows <- Filter(function(r) identical(r$service, "string-db"), manager$.context$snapshot$external_resources)
    lapply(rows, function(r) r[setdiff(names(r), "query_date")])
}

# What two stores can share: the value, and the entry without its store references (each store has its own owner
# incarnation, so the references differ between any two runs) and without the clock.
k361Comparable <- function(out) {
    entry <- out$entry
    entry[c("saved_at", "reference", "ranking")] <- NULL
    entry$stored$reference <- NULL
    list(status = out$run$status, value = out$run$value, entry = entry, ranking = out$ranking$value)
}

k361Parity <- function(fixture_split, fixture_sync, request) {
    mock <- newStringMock(results_tsv = intEnrTerms, known = function(ids) ids[seq_along(ids) %% 2L == 0L])
    localNetworkFailure()
    httr2::local_mocked_responses(mock$handler)
    captured <- k361Phases(fixture_split$manager, request)
    expect_s3_class(captured, "integration_string_captured")
    # Phase A left what a refused query leaves: the saved ranking, no answer, no string-db row.
    expect_length(k361Resources(fixture_split$manager), 0L)
    expect_length(fixture_split$manager$.context$snapshot$exports[[INTEGRATION_MODEL_OPERATION]]$enrichment, 0L)
    args <- list(ranked = captured$ranked, species = captured$species, options = captured$options, api_key = k361Key())
    args$options$poll_interval_seconds <- 0
    body <- integrationStringBackgroundBody(args, NULL)
    expect_identical(body$kind, "response")
    split <- runIntegrationEnrichment(fixture_split$manager, request, api_key = NULL,
        query = integrationStringReplay(body$response))
    sync <- runIntegrationEnrichment(fixture_sync$manager, request, api_key = k361Key(), query = function(ranked, api_key,
        species, options) body$response)
    list(split = split, sync = sync, response = body$response)
}

test_that("KIT-361 (4): the split run equals the synchronous run from a fresh store, and as a second run", {
    skip_if_not_installed("httr2")
    request <- list(factor = "Factor1", view = "proteomics", database = "string")
    split <- intEnrModel(intEnrProject())
    sync <- intEnrModel(intEnrProject())
    out <- k361Parity(split, sync, request)
    expect_identical(k361Comparable(out$split), k361Comparable(out$sync))
    # Both string-db rows (the query and the name look-up), the same on both routes.
    rows <- k361Resources(split$manager)
    expect_length(rows, 2L)
    expect_identical(rows, k361Resources(sync$manager))
    expect_identical(vapply(rows, function(r) sub(",.*$", "", r$query_summary), ""), c("values/ranks enrichment", "name look-up"))
    # The stored answer is the same table.
    stored <- function(fixture, out) withWorkflowStateScope(fixture$manager, function()
        materializeWorkflowTable(fixture$manager$.context, out$entry$stored$reference))
    expect_identical(stored(split, out$split), stored(sync, out$sync))
    # A second run on the same stores (the ranking is a hit in phase A now).
    again <- k361Phases(split$manager, request)
    expect_s3_class(again, "integration_string_captured")
    expect_identical(again$ranked, k361Phases(sync$manager, request)$ranked)
    second <- runIntegrationEnrichment(split$manager, request, api_key = NULL, query = integrationStringReplay(out$response))
    expect_identical(second$run$value, out$split$run$value)
})

test_that("KIT-361 (A361-07): a phase B given another list refuses before any record row, with the kernel's class", {
    skip_if_not_installed("httr2")
    request <- list(factor = "Factor1", view = "proteomics", database = "string")
    fixture <- intEnrModel(intEnrProject())
    mock <- newStringMock(results_tsv = intEnrTerms)
    localNetworkFailure()
    httr2::local_mocked_responses(mock$handler)
    captured <- k361Phases(fixture$manager, request)
    args <- list(ranked = captured$ranked, species = captured$species, options = captured$options, api_key = k361Key())
    args$options$poll_interval_seconds <- 0
    response <- integrationStringBackgroundBody(args, NULL)$response
    expect_true(integrationStringResponseMatches(response, captured$ranked, 9606L, 0.05, -1L))
    other <- captured$ranked
    other$value[[1L]] <- other$value[[1L]] + 1
    expect_false(integrationStringResponseMatches(response, other, 9606L, 0.05, -1L))
    expect_false(integrationStringResponseMatches(response, captured$ranked, 10090L, 0.05, -1L))
    expect_false(integrationStringResponseMatches(response, captured$ranked, 9606L, 0.1, -1L))
    expect_false(integrationStringResponseMatches(response, captured$ranked, 9606L, 0.05, 1L))
    stale <- response
    stale$request$identifiers_sha256 <- strrep("0", 64L)
    expect_error(runIntegrationEnrichment(fixture$manager, request, api_key = NULL, query = integrationStringReplay(stale)),
        class = "integration_enrichment_response_mismatch")
    expect_length(k361Resources(fixture$manager), 0L)
    # The kernel's own check still refuses a saved answer for another list (unchanged by the shared function).
    expect_error(runIntegrationEnrichment(fixture$manager, request, response = stale), class = "integration_enrichment_response_mismatch")
})

test_that("KIT-361 (4): the reference route splits and joins the same way, and a pre-query refusal reaches no query", {
    skip_if_not_installed("httr2")
    request <- k433Request()
    split <- k433Project()
    sync <- k433Project()
    mock <- k433Mock()
    k433Network()
    captured <- k361Phases(split$manager, request)
    expect_s3_class(captured, "integration_string_captured")
    expect_identical(as.character(captured$species), "93061")
    args <- list(ranked = captured$ranked, species = captured$species, options = captured$options, api_key = k361Key())
    args$options$poll_interval_seconds <- 0
    body <- integrationStringBackgroundBody(args, NULL)
    expect_identical(body$kind, "response")
    a <- runIntegrationEnrichment(split$manager, request, api_key = NULL, query = integrationStringReplay(body$response))
    b <- runIntegrationEnrichment(sync$manager, request, api_key = k361Key(), query = function(...) body$response)
    expect_identical(k361Comparable(a), k361Comparable(b))
    expect_identical(a$run$value$reference_route, b$run$value$reference_route)
    expect_identical(k361Resources(split$manager), k361Resources(sync$manager))
    # Too few identifiers mapped: refused before the query, so no capture and nothing for a child to do.
    few <- k433Project(n_unmapped = 395L)
    expect_error(k361Phases(few$manager, request), class = "integration_enrichment_too_few_mapped")
})

#' The child's answer, built in a frame of its own with its own STRING double: the key is put back into a copy of the recorded
#' arguments only here, so no request log or frame the test session can reach holds it.
k361Answer <- function(args) {
    args$api_key <- k361Key()
    args$options$poll_interval_seconds <- 0
    mock <- newStringMock(results_tsv = intEnrTerms)
    httr2::local_mocked_responses(mock$handler)
    integrationStringBackgroundBody(args, NULL)
}

# --- the module -----------------------------------------------------------------------------------------------------------

k361Task <- function() {
    task <- new.env(parent = emptyenv())
    task$alive <- TRUE
    task$cancels <- 0L
    task$cleanups <- 0L
    task$outcome <- list(status = "crashed", message = "not set")
    task$task <- list(dir = tempfile("fake-task-"), is_alive = function() task$alive, progress = function() NULL,
        collect = function() task$outcome,
        cancel = function() { task$cancels <- task$cancels + 1L; task$alive <- FALSE; invisible(NULL) },
        cleanup = function() { task$cleanups <- task$cleanups + 1L; invisible(NULL) })
    task
}

#' The tab on a real fixture project with the launcher, the notices and the buttons recorded.
k361Tab <- function(env = parent.frame(), launcher_error = NULL) {
    log <- new.env(parent = emptyenv())
    log$notes <- list()
    log$removed <- character()
    log$disabled <- 0L
    log$enabled <- 0L
    log$launched <- list()
    log$tasks <- list()
    testthat::local_mocked_bindings(
        showNotification = function(ui, action = NULL, duration = 5, closeButton = TRUE, id = NULL, type = "default",
            session = NULL) {
            log$notes[[length(log$notes) + 1L]] <- list(text = paste(as.character(ui), collapse = " "), id = id, type = type,
                duration = duration, closeButton = closeButton)
            invisible(id)
        },
        removeNotification = function(id, session = NULL) { log$removed <- c(log$removed, id); invisible(NULL) },
        .package = "shiny", .env = env)
    testthat::local_mocked_bindings(
        enable = function(id, ...) { log$enabled <- log$enabled + 1L; invisible(NULL) },
        disable = function(id, ...) { log$disabled <- log$disabled + 1L; invisible(NULL) },
        .package = "shinyjs", .env = env)
    withr::local_options(multischolar.enrichment_background = TRUE,
        multischolar.background_launcher = function(code, args) {
            if (!is.null(launcher_error)) stop(launcher_error)
            fake <- k361Task()
            # The key is not kept: a copy here would sit in the log, which the test session can reach.
            log$launched[[length(log$launched) + 1L]] <- list(code = code, args = args[setdiff(names(args), "api_key")],
                arg_names = names(args), has_key = identical(args$api_key, k361Key()))
            log$tasks[[length(log$tasks) + 1L]] <- fake
            fake$task
        }, .local_envir = env)
    log$notice <- function(id) Filter(function(note) identical(note$id, id), log$notes)
    log$wait <- function(session, seconds = 20, until) {
        deadline <- Sys.time() + seconds
        while (!until() && Sys.time() < deadline) { later::run_now(0.1); session$flushReact() }
    }
    log
}

k361Inputs <- function(database = "string", key = "") {
    list(factor = "Factor1", view = "proteomics", database = database, correlation_method = "pearson", min_samples = 5L,
        seed = 20261121L, string_species = 9606L, string_fdr = 0.05, kegg_organism = "hsa", reactome_organism = "Homo sapiens",
        min_set_size = 5L, max_set_size = 500L, string_key = key)
}

k361Bus <- function(fixture) {
    bus <- do.call(shiny::reactiveValues, omicWorkflowInitialBus(integrationGuiConfig()$shell))
    bus$state_manager <- fixture$manager
    bus$integration_model <- list(reference = fixture$run$reference, status = fixture$run$status)
    bus
}

#' Runs `code` in the Enrichment tab's server (a testServer) on a fixture project, the STRING double active.
k361WithTab <- function(code, launcher_error = NULL, query = integrationStringRankedEnrichment) {
    skip_if_not_installed("httr2")
    paths <- intEnrProject()
    fixture <- intEnrModel(paths)
    bus <- k361Bus(fixture)
    log <- k361Tab(launcher_error = launcher_error)
    log$mock <- newStringMock(results_tsv = intEnrTerms)
    localNetworkFailure()
    httr2::local_mocked_responses(log$mock$handler)
    log$fixture <- fixture
    log$bus <- bus
    no_progress <- function(message, value, expr, ...) force(expr)
    shiny::testServer(mod_integration_enrichment_server, args = list(workflow_data = bus, paths = paths, query = query,
        withProgressFn = no_progress), expr = {
        session$flushReact()
        do.call(session$setInputs, k361Inputs())
        !!code
    })
    invisible(log)
}

k361Clicks <- new.env()
k361Clicks$n <- 0L
# One click as the browser sends it: the key is typed, Run is pressed, the client empties the field (the server asked it to).
k361Run <- function(session, key = k361Key()) {
    k361Clicks$n <- k361Clicks$n + 1L
    session$setInputs(string_key = key)
    session$setInputs(run = k361Clicks$n)
    session$setInputs(string_key = "")
}

test_that("KIT-361 (1, 2): Run starts a child and does not query STRING in its flush; the notice has Cancel; Run and Download are disabled", {
    k361WithTab(quote({
        # Positive control: after Run and before the client empties the field, the tab's state reaches the key (input store).
        k361Clicks$n <- k361Clicks$n + 1L
        session$setInputs(string_key = k361Key())
        session$setInputs(run = k361Clicks$n)
        expect_true(k361Contains(bg))
        session$setInputs(string_key = "")
        expect_length(log$mock$log$requests, 0L)
        expect_length(log$launched, 1L)
        expect_identical(log$launched[[1L]]$code, INTEGRATION_STRING_BACKGROUND_CODE)
        expect_identical(log$launched[[1L]]$arg_names, c("ranked", "species", "options", "api_key"))
        expect_true(log$launched[[1L]]$has_key)
        expect_true(bg$active)
        working <- log$notice("enrich_working")
        expect_length(working, 1L)
        expect_match(working[[1L]]$text, "enrich_cancel", fixed = TRUE)
        expect_match(working[[1L]]$text, integrationGuiTexts()[["enrich_running_string_background"]], fixed = TRUE)
        expect_null(working[[1L]]$duration)
        expect_false(working[[1L]]$closeButton)
        expect_identical(log$disabled, 2L)
        expect_identical(log$enabled, 0L)
        # The key is in no stored frame once the client has emptied the field.
        expect_false(k361Contains(bg))
        expect_false(k361Contains(state))
        expect_false(k361Contains(log$notes))
        # The synchronous route's notice is unchanged and not promised a Cancel.
        expect_false(grepl("Cancel", integrationGuiTexts()[["enrich_running_string"]], fixed = TRUE))
        # The scanner sees a closure kept on the state: the control.
        control <- new.env()
        local({ secret <- k361Key(); control$handler <- function() secret })
        expect_true(k361Contains(control))
    }))
})

test_that("KIT-361 (A361-03, check 5): with setup_shiny_logger() active, the sentinel reaches stderr in no ending of a background Run", {
    withr::defer({
        logger::log_appender(logger::appender_console)
        logger::log_layout(logger::layout_simple)
        logger::log_formatter(logger::formatter_glue_or_sprintf)
        logger::log_threshold(logger::INFO)
        logger::delete_logger_index(index = 2)
    })
    setup_shiny_logger()
    stream <- utils::capture.output({
        logger::log_info("kit361 stderr canary")
        k361WithTab(quote({
            k361Run(session)
            session$setInputs(enrich_cancel = 1)
            k361Run(session)
            log$tasks[[2L]]$outcome <- list(status = "crashed", message = "the background task ended without a result", exit_status = 3L)
            log$tasks[[2L]]$alive <- FALSE
            log$wait(session, 20, until = function() !isTRUE(bg$active))
            k361Run(session)
            log$tasks[[3L]]$outcome <- list(status = "ok", value = k361Answer(log$launched[[3L]]$args))
            log$tasks[[3L]]$alive <- FALSE
            log$wait(session, 20, until = function() !isTRUE(bg$active))
            expect_false(bg$active)
            k361Run(session)
            refusal <- list(kind = "refused", class = c("integration_enrichment_service_timeout", "integration_enrichment_refused",
                "integration_refused", "error", "condition"), message = "STRING was asked 90 times over 900 seconds and its last status was \"running\"",
                fields = list(polls = 90L, elapsed_seconds = 900, last_status = "running"))
            log$tasks[[4L]]$outcome <- list(status = "ok", value = refusal)
            log$tasks[[4L]]$alive <- FALSE
            log$wait(session, 20, until = function() !isTRUE(bg$active))
            expect_false(bg$active)
            expect_length(log$launched, 4L)
        }))
        # The launcher-failure ending is the one that writes a log line (log_warn).
        k361WithTab(quote({
            k361Run(session)
            expect_false(bg$active)
        }), launcher_error = "the child could not start")
    }, type = "message")
    expect_true(any(grepl("kit361 stderr canary", stream, fixed = TRUE)))
    expect_false(any(grepl(k361Key(), stream, fixed = TRUE)))
})

test_that("KIT-361 (A361-06): a second Run, a Download while STRING runs, and a Cancel when idle do nothing; a late end is a no-op", {
    k361WithTab(quote({
        session$setInputs(enrich_cancel = 1)
        expect_length(log$notes, 0L)
        expect_identical(log$disabled, 0L)
        k361Run(session)
        k361Run(session)
        session$setInputs(database = "kegg")
        session$setInputs(download = 1)
        session$setInputs(database = "string")
        expect_length(log$launched, 1L)
        expect_length(log$notice("enrich_working"), 1L)
        session$setInputs(enrich_cancel = 2)
        session$setInputs(enrich_cancel = 3)
        expect_identical(log$tasks[[1L]]$cancels, 1L)
        expect_length(log$notice("enrich_cancelled"), 1L)
        expect_false(bg$active)
        before <- length(log$notes)
        log$tasks[[1L]]$alive <- FALSE
        log$wait(session, 2, until = function() FALSE)
        expect_identical(length(log$notes), before)
        expect_null(bus$integration_enrichment)
    }))
})

test_that("KIT-361 (3): a cancel leaves only the saved ranking: no row, no stored answer, no head entry, status unchanged", {
    k361WithTab(quote({
        manager <- log$fixture$manager
        status_before <- shiny::isolate(bus$tab_status)
        k361Run(session)
        expect_true(bg$active)
        # Phase A saved the ranking (as a refused query does today).
        expect_length(Filter(function(r) identical(r$service, "string-db"), manager$.context$snapshot$external_resources), 0L)
        session$setInputs(enrich_cancel = 1)
        expect_identical(log$tasks[[1L]]$cancels, 1L)
        expect_identical(log$tasks[[1L]]$cleanups, 1L)
        expect_false(bg$active)
        expect_null(bg$task)
        expect_null(bg$handler)
        expect_true("enrich_working" %in% log$removed)
        expect_identical(log$enabled, 2L)
        cancelled <- log$notice("enrich_cancelled")
        expect_length(cancelled, 1L)
        expect_match(cancelled[[1L]]$text, "The enrichment was cancelled. No result was kept.", fixed = TRUE)
        expect_length(Filter(function(r) identical(r$service, "string-db"), manager$.context$snapshot$external_resources), 0L)
        expect_length(manager$.context$snapshot$exports[[INTEGRATION_MODEL_OPERATION]]$enrichment, 0L)
        expect_null(shiny::isolate(bus$integration_enrichment))
        expect_identical(shiny::isolate(bus$tab_status), status_before)
        expect_null(shiny::isolate(state$run))
        expect_false(k361Contains(bg))
        # Run is available again.
        k361Run(session)
        expect_length(log$launched, 2L)
    }))
})

test_that("KIT-361: a finished query is accepted by the replay; a refusal from the child shows today's sentence; a timeout keeps its fields", {
    k361WithTab(quote({
        manager <- log$fixture$manager
        k361Run(session)
        log$tasks[[1L]]$outcome <- list(status = "ok", value = k361Answer(log$launched[[1L]]$args))
        log$tasks[[1L]]$alive <- FALSE
        log$wait(session, 20, until = function() !isTRUE(bg$active))
        expect_false(bg$active)
        expect_false(is.null(shiny::isolate(state$run)))
        expect_identical(shiny::isolate(bus$tab_status$integration_enrichment), "complete")
        expect_false(is.null(shiny::isolate(bus$integration_enrichment)))
        expect_length(Filter(function(r) identical(r$service, "string-db"), manager$.context$snapshot$external_resources), 2L)
        expect_identical(log$tasks[[1L]]$cleanups, 1L)
        expect_identical(log$enabled, 2L)
        expect_false(k361Contains(manager$.context$snapshot))
        expect_false(k361Contains(bg))
        # A timeout reaches the screen as the refusal the synchronous route shows, with the time and the last status.
        k361Run(session)
        timeout <- list(kind = "refused", class = c("integration_enrichment_service_timeout", "integration_enrichment_refused",
            "integration_refused", "error", "condition"), message = "STRING was asked 90 times over 900 seconds and its last status was \"running\"",
            fields = list(polls = 90L, elapsed_seconds = 900, last_status = "running"))
        log$tasks[[2L]]$outcome <- list(status = "ok", value = timeout)
        log$tasks[[2L]]$alive <- FALSE
        log$wait(session, 20, until = function() !isTRUE(bg$active))
        expect_false(bg$active)
        error <- shiny::isolate(state$error)
        expect_identical(error$detail, timeout$message)
        expect_identical(error$sentence, integrationRefusalText(backgroundRebuildCondition(timeout))$sentence)
        expect_false(k361Contains(bg))
    }))
})

test_that("KIT-361: a crashed child gives the crash notice and an idle tab; a launcher that throws starts nothing", {
    k361WithTab(quote({
        k361Run(session)
        log$tasks[[1L]]$outcome <- list(status = "crashed", message = "the background task ended without a result", exit_status = 3L)
        log$tasks[[1L]]$alive <- FALSE
        log$wait(session, 20, until = function() !isTRUE(bg$active))
        crashed <- log$notice("enrich_crashed")
        expect_length(crashed, 1L)
        expect_match(crashed[[1L]]$text, "The enrichment stopped unexpectedly. No result was kept.", fixed = TRUE)
        expect_match(crashed[[1L]]$text, "exit status 3", fixed = TRUE)
        expect_null(shiny::isolate(state$run))
        expect_identical(log$enabled, 2L)
        expect_false(k361Contains(bg))
    }))
    k361WithTab(quote({
        k361Run(session)
        expect_false(bg$active)
        expect_identical(log$disabled, 0L)
        expect_length(log$notice("enrich_crashed"), 1L)
        expect_length(log$notice("enrich_working"), 0L)
        expect_null(shiny::isolate(state$error))
        expect_false(k361Contains(bg))
    }), launcher_error = "the child could not start")
})

test_that("KIT-361: no key leaves a refusal as today and starts no child; a pre-query refusal starts none either", {
    k361WithTab(quote({
        k361Run(session, key = "")
        expect_length(log$launched, 0L)
        expect_false(bg$active)
        expect_identical(shiny::isolate(state$error), integrationRefusalText(tryCatch(
            integrationEnrichmentRefuse("integration_enrichment_key_missing"), error = function(e) e)))
        # Fewer features than the floor: the refusal comes from phase A.
        session$setInputs(min_samples = 100000L)
        k361Run(session)
        expect_length(log$launched, 0L)
        expect_false(is.null(shiny::isolate(state$error)))
    }))
})

test_that("KIT-361: a model change while the query runs cancels it with the stale notice and keeps nothing", {
    k361WithTab(quote({
        k361Run(session)
        expect_true(bg$active)
        bus$integration_model <- list(reference = log$fixture$run$reference, status = "changed")
        session$flushReact()
        expect_identical(log$tasks[[1L]]$cancels, 1L)
        expect_false(bg$active)
        expect_length(log$notice("enrich_stale"), 1L)
        expect_null(shiny::isolate(bus$integration_enrichment))
        expect_null(shiny::isolate(state$run))
        expect_false(k361Contains(bg))
    }))
})

test_that("KIT-361: the window closing during a query kills the child and clears the stored closures", {
    k361WithTab(quote({
        k361Run(session)
        expect_true(bg$active)
        session$close()
        expect_identical(log$tasks[[1L]]$cancels, 1L)
        expect_identical(log$tasks[[1L]]$cleanups, 1L)
        expect_false(bg$active)
        expect_null(bg$handler)
        expect_null(bg$task)
        expect_false(k361Contains(bg))
    }))
})

test_that("KIT-361 (9): the download is a background task with no key; its tables are kept as the synchronous call keeps them; a cancel keeps none", {
    k361WithTab(quote({
        session$setInputs(database = "kegg")
        session$setInputs(download = 1)
        expect_length(log$launched, 1L)
        expect_identical(log$launched[[1L]]$code, INTEGRATION_DOWNLOAD_BACKGROUND_CODE)
        expect_identical(log$launched[[1L]]$args, list(database = "kegg", organism = "hsa"))
        expect_false(k361Contains(log$launched[[1L]]))
        expect_true(bg$active)
        working <- log$notice("enrich_working")
        expect_match(working[[1L]]$text, integrationGuiTexts()[["enrich_downloading_background"]], fixed = TRUE)
        k361Run(session)
        expect_length(log$launched, 1L)
        session$setInputs(enrich_cancel = 1)
        expect_null(shiny::isolate(state$mapping[["kegg"]]))
        expect_match(log$notice("enrich_cancelled")[[1L]]$text, "The download was cancelled. No tables were kept.", fixed = TRUE)
        expect_false(bg$active)
        # A finished download.
        session$setInputs(download = 2)
        mapping <- list(database = "KEGG", release = "KEGG fixture", sha256 = strrep("a", 64L), url = "u",
            downloaded_at = "2026-12-19T00:00:00+0000", table = data.frame(pathway = "path:hsa00010", compound = "cpd:C00001",
                name = "Glycolysis", stringsAsFactors = FALSE))
        log$tasks[[2L]]$outcome <- list(status = "ok", value = list(kind = "mapping", mapping = mapping))
        log$tasks[[2L]]$alive <- FALSE
        log$wait(session, 20, until = function() !isTRUE(bg$active))
        expect_identical(shiny::isolate(state$mapping[["kegg"]]), mapping)
        expect_null(shiny::isolate(state$download_error))
        # A refused download shows the refusal and keeps no tables.
        session$setInputs(download = 3)
        refused <- list(kind = "refused", class = c("integration_enrichment_download_failed", "integration_enrichment_refused",
            "integration_refused", "error", "condition"), message = "https://example.org: HTTP status 503", fields = list())
        log$tasks[[3L]]$outcome <- list(status = "ok", value = refused)
        log$tasks[[3L]]$alive <- FALSE
        log$wait(session, 20, until = function() !isTRUE(bg$active))
        expect_identical(shiny::isolate(state$download_error)$detail, refused$message)
    }))
})

test_that("KIT-361: an injected query or a switched-off route keeps today's synchronous code, and the notice it shows", {
    seen <- new.env()
    seen$calls <- 0L
    stand_in <- function(ranked, api_key, species, options) {
        seen$calls <- seen$calls + 1L
        options$poll_interval_seconds <- 0
        integrationStringRankedEnrichment(ranked, api_key, species, options)
    }
    k361WithTab(quote({
        k361Run(session)
        expect_length(log$launched, 0L)
        expect_false(bg$active)
        expect_false(is.null(shiny::isolate(state$run)))
    }), query = stand_in)
    expect_identical(seen$calls, 1L)
})
