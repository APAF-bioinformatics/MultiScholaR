# KIT-361 implementation audit, diagnostic only (branch kit-361-diag; never merged). Where does the invented sentinel key
# stay reachable after a launch? Part A: the tab under shiny::testServer with a harness that keeps no key of its own,
# against variants that reproduce the implementer's harness and a client that never empties the field. Part B: a real
# Shiny session in a real headless browser (shinytest2), the real ExtendedTask and the real backgroundTaskStart with a
# base-R delay body (no STRING call, no network, no real key). Every measurement is printed as a "K361DIAG" line.

k361dBorrow <- function(file, env = parent.frame()) {
    for (expr in parse(testthat::test_path(file))) {
        if (is.call(expr) && identical(expr[[1L]], as.name("<-"))) eval(expr, envir = env)
    }
    invisible(NULL)
}
k361dBorrow("test-integration-enrichment.R")

# The sentinel is built at run time (no closure made in this file carries it as one string).
k361Key <- function() paste(c("kit361-sentinel", "not-a-real-key", "Qm3x"), collapse = "-")
k361Contains <- function(x) length(grepRaw(k361Key(), serialize(x, NULL), fixed = TRUE)) > 0L
k361dMarker <- function() paste(c("kit361", "launcher", "frame", "marker"), collapse = "-")
k361dHasMarker <- function(x) length(grepRaw(k361dMarker(), serialize(x, NULL), fixed = TRUE)) > 0L

k361dReport <- function(case, measure, value) {
    cat(sprintf("K361DIAG\t%s\t%s\t%s\n", case, measure, paste(format(value), collapse = " | ")))
    invisible(value)
}

# The paths from `root` to every value that holds the sentinel, breadth first (shortest first). Classed lists (Shiny's
# output proxy, reactivevalues, session proxies) are read unclassed with .subset2, never through their `[[` methods;
# active bindings are skipped; lazy bindings are forced (marked {lazy}) -- so a route that exists only through an unforced
# promise's environment is NOT seen by this walker (serialize() sees it): run it after the serialize() checks.
k361dWhere <- function(root, rootname = "root", max_nodes = 600000L, max_found = 12L, pattern = k361Key()) {
    seen <- new.env(hash = TRUE, parent = emptyenv())
    objs <- vector("list", 4096L)
    paths <- character(4096L)
    head <- 1L
    tail <- 0L
    push <- function(obj, p) {
        tail <<- tail + 1L
        if (tail > length(objs)) {
            length(objs) <<- 2L * length(objs)
            length(paths) <<- length(objs)
        }
        objs[tail] <<- list(obj)
        paths[[tail]] <<- p
    }
    push(root, rootname)
    found <- character()
    visited <- 0L
    while (head <= tail && length(found) < max_found && visited < max_nodes) {
        x <- objs[[head]]
        p <- paths[[head]]
        objs[head] <- list(NULL)
        head <- head + 1L
        visited <- visited + 1L
        if (is.null(x)) next
        if (is.environment(x)) {
            if (isNamespace(x) || identical(x, globalenv()) || identical(x, baseenv()) || identical(x, emptyenv()) ||
                identical(x, environment(k361dWhere)) || startsWith(environmentName(x), "package:")) next
            id <- rlang::obj_address(x)
            if (!is.null(seen[[id]])) next
            seen[[id]] <- TRUE
            for (nm in ls(x, all.names = TRUE, sorted = FALSE)) {
                if (isTRUE(tryCatch(bindingIsActive(nm, x), error = function(e) TRUE))) next
                lazy <- isTRUE(tryCatch(rlang::env_binding_are_lazy(x, nm), error = function(e) FALSE))
                value <- tryCatch(get(nm, envir = x, inherits = FALSE), error = function(e) NULL)
                push(value, paste0(p, "$", nm, if (lazy) "{lazy}"))
            }
            push(parent.env(x), paste0(p, "^"))
            next
        }
        if (is.function(x)) {
            if (identical(typeof(x), "closure")) push(environment(x), paste0(p, "()"))
            next
        }
        if (is.atomic(x)) {
            hit <- (is.character(x) && any(grepl(pattern, x, fixed = TRUE))) ||
                (is.raw(x) && length(grepRaw(pattern, x, fixed = TRUE)) > 0L) ||
                (is.character(names(x)) && any(grepl(pattern, names(x), fixed = TRUE))) ||
                (is.character(attr(x, "levels")) && any(grepl(pattern, attr(x, "levels"), fixed = TRUE)))
            if (hit) found <- c(found, p)
            next
        }
        if (is.language(x)) {
            if (any(grepl(pattern, deparse(x), fixed = TRUE))) found <- c(found, p)
            next
        }
        if (is.list(x) || is.pairlist(x)) {
            ux <- if (is.pairlist(x)) as.list(x) else unclass(x)
            nms <- names(ux)
            for (i in seq_along(ux)) {
                step <- if (!is.null(nms) && !is.na(nms[[i]]) && nzchar(nms[[i]])) paste0("$", nms[[i]]) else paste0("[[", i, "]]")
                push(.subset2(ux, i), paste0(p, step))
            }
            at <- attributes(x)
            at[c("names", "class", "row.names")] <- NULL
            if (length(at)) push(at, paste0(p, "@attr"))
            next
        }
        if (isS4(x)) push(attributes(x), paste0(p, "@slots"))
    }
    list(found = found, visited = visited, exhausted = head > tail)
}

k361dReportWhere <- function(case, root, rootname, pattern = k361Key()) {
    where <- k361dWhere(root, rootname, pattern = pattern)
    k361dReport(case, "walker_nodes_visited", where$visited)
    k361dReport(case, "walker_exhausted", where$exhausted)
    k361dReport(case, "walker_paths_found", length(where$found))
    for (path in where$found) k361dReport(case, "walker_path", path)
    where
}

# --- Part A: the tab under testServer -------------------------------------------------------------------------------------

k361dTask <- function() {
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

k361dNoProgress <- function(message, value, expr) force(expr)

# keep_key: the fake launcher records its arguments with the key (as the implementer's harness does); marker: the launcher
# is made in a frame that also binds a marker string, so that the frame holding `launcher` can be recognised.
k361dTab <- function(env = parent.frame(), keep_key = FALSE, marker = FALSE) {
    log <- new.env(parent = emptyenv())
    log$notes <- list()
    log$launched <- list()
    log$tasks <- list()
    frame_marker <- if (marker) k361dMarker()
    testthat::local_mocked_bindings(
        showNotification = function(ui, action = NULL, duration = 5, closeButton = TRUE, id = NULL, type = "default",
            session = NULL) {
            log$notes[[length(log$notes) + 1L]] <- list(text = paste(as.character(ui), collapse = " "), id = id)
            invisible(id)
        },
        removeNotification = function(id, session = NULL) invisible(NULL),
        .package = "shiny", .env = env)
    testthat::local_mocked_bindings(enable = function(id, ...) invisible(NULL), disable = function(id, ...) invisible(NULL),
        .package = "shinyjs", .env = env)
    withr::local_options(multischolar.enrichment_background = TRUE,
        multischolar.background_launcher = function(code, args) {
            fake <- k361dTask()
            log$launched[[length(log$launched) + 1L]] <- if (keep_key) list(code = code, args = args) else
                list(code = code, args = args[setdiff(names(args), "api_key")], has_key = identical(args$api_key, k361Key()))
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

k361dInputs <- function() {
    list(factor = "Factor1", view = "proteomics", database = "string", correlation_method = "pearson", min_samples = 5L,
        seed = 20261121L, string_species = 9606L, string_fdr = 0.05, kegg_organism = "hsa", reactome_organism = "Homo sapiens",
        min_set_size = 5L, max_set_size = 500L, string_key = "")
}

k361dBus <- function(fixture) {
    bus <- do.call(shiny::reactiveValues, omicWorkflowInitialBus(integrationGuiConfig()$shell))
    bus$state_manager <- fixture$manager
    bus$integration_model <- list(reference = fixture$run$reference, status = fixture$run$status)
    bus
}

# progress_in_frame: the progress stand-in is made in this function's frame (as the implementer's harness does), so the
# module's outer frame reaches this frame and `log`.
k361dWithTab <- function(code, keep_key = FALSE, progress_in_frame = FALSE, marker = FALSE) {
    skip_if_not_installed("httr2")
    paths <- intEnrProject()
    fixture <- intEnrModel(paths)
    bus <- k361dBus(fixture)
    log <- k361dTab(keep_key = keep_key, marker = marker)
    localNetworkFailure()
    log$fixture <- fixture
    log$clicks <- 0L
    progress <- if (progress_in_frame) function(message, value, expr) force(expr) else k361dNoProgress
    shiny::testServer(mod_integration_enrichment_server, args = list(workflow_data = bus, paths = paths,
        withProgressFn = progress), expr = {
        session$flushReact()
        do.call(session$setInputs, k361dInputs())
        !!code
    })
    invisible(log)
}

# One click: the key is typed, Run is pressed, and (echo) the client empties the field as the server asked it to.
k361dRun <- function(session, log, echo = TRUE) {
    log$clicks <- log$clicks + 1L
    session$setInputs(string_key = k361Key())
    session$setInputs(run = log$clicks)
    if (echo) session$setInputs(string_key = "")
    invisible(NULL)
}

# The answer the child would return, computed in a frame of its own (the STRING double and its record of the request go
# with that frame).
k361dResponse <- function(args) {
    mock <- newStringMock(results_tsv = intEnrTerms)
    localNetworkFailure()
    httr2::local_mocked_responses(mock$handler)
    args$api_key <- k361Key()
    args$options$poll_interval_seconds <- 0
    integrationStringBackgroundBody(args, NULL)
}

k361dMeasure <- function(case, bg, state, session) {
    out <- c(bg = k361Contains(bg), state = k361Contains(state), session = k361Contains(session))
    for (name in names(out)) k361dReport(case, paste0("contains_", name), out[[name]])
    out
}

test_that("K361DIAG C1: clean harness, client empties the field: no key reachable while running or after any ending", {
    k361dWithTab(quote({
        k361dRun(session, log)
        k361dReport("C1", "launched_count", length(log$launched))
        k361dReport("C1", "launcher_received_key", isTRUE(log$launched[[1L]]$has_key))
        k361dReport("C1", "bg_active", isTRUE(bg$active))
        expect_true(isTRUE(log$launched[[1L]]$has_key))
        expect_true(bg$active)
        expect_identical(unname(k361dMeasure("C1 running", bg, state, session)), c(FALSE, FALSE, FALSE))
        # Cancel.
        session$setInputs(enrich_cancel = 1)
        expect_false(bg$active)
        expect_identical(unname(k361dMeasure("C1 after cancel", bg, state, session)), c(FALSE, FALSE, FALSE))
        # Crash.
        k361dRun(session, log)
        log$tasks[[2L]]$outcome <- list(status = "crashed", message = "the background task ended without a result", exit_status = 3L)
        log$tasks[[2L]]$alive <- FALSE
        log$wait(session, 20, until = function() !isTRUE(bg$active))
        expect_identical(unname(k361dMeasure("C1 after crash", bg, state, session)), c(FALSE, FALSE, FALSE))
        # A refusal from the child (timeout).
        k361dRun(session, log)
        log$tasks[[3L]]$outcome <- list(status = "ok", value = list(kind = "refused", class = c("integration_enrichment_service_timeout",
            "integration_enrichment_refused", "integration_refused", "error", "condition"),
            message = "STRING was asked 90 times over 900 seconds", fields = list(polls = 90L, elapsed_seconds = 900, last_status = "running")))
        log$tasks[[3L]]$alive <- FALSE
        log$wait(session, 20, until = function() !isTRUE(bg$active))
        expect_false(is.null(shiny::isolate(state$error)))
        expect_identical(unname(k361dMeasure("C1 after refusal", bg, state, session)), c(FALSE, FALSE, FALSE))
        # Success (phase B writes the rows and the stored answer).
        k361dRun(session, log)
        value <- k361dResponse(log$launched[[4L]]$args)
        k361dReport("C1", "child_outcome_holds_key", k361Contains(value))
        log$tasks[[4L]]$outcome <- list(status = "ok", value = value)
        log$tasks[[4L]]$alive <- FALSE
        log$wait(session, 20, until = function() !isTRUE(bg$active))
        k361dReport("C1", "success_run_kept", !is.null(shiny::isolate(state$run)))
        expect_false(is.null(shiny::isolate(state$run)))
        expect_identical(unname(k361dMeasure("C1 after success", bg, state, session)), c(FALSE, FALSE, FALSE))
        k361dReport("C1 after success", "contains_manager", k361Contains(log$fixture$manager))
        # Stale (the model changes while the query runs).
        k361dRun(session, log)
        workflow_data$integration_model <- list(reference = log$fixture$run$reference, status = "changed")
        session$flushReact()
        expect_false(bg$active)
        expect_identical(unname(k361dMeasure("C1 after stale", bg, state, session)), c(FALSE, FALSE, FALSE))
        # Session end while running.
        workflow_data$integration_model <- list(reference = log$fixture$run$reference, status = "again")
        session$flushReact()
        k361dRun(session, log)
        expect_true(bg$active)
        expect_identical(unname(k361dMeasure("C1 running (6)", bg, state, session)), c(FALSE, FALSE, FALSE))
        session$close()
        expect_false(bg$active)
        expect_identical(unname(k361dMeasure("C1 after session end", bg, state, session)), c(FALSE, FALSE, FALSE))
    }))
})

test_that("K361DIAG C2: clean harness, the client has not emptied the field: the key is reachable through the session's input only", {
    k361dWithTab(quote({
        k361dRun(session, log, echo = FALSE)
        expect_true(bg$active)
        expect_identical(unname(k361dMeasure("C2 running, field not emptied", bg, state, session)), c(TRUE, TRUE, TRUE))
        k361dReport("C2", "input_store_holds_key", identical(shiny::isolate(input$string_key), k361Key()))
        session$setInputs(string_key = "")
        expect_identical(unname(k361dMeasure("C2 running, field emptied", bg, state, session)), c(FALSE, FALSE, FALSE))
        # The path, with the key back in the input store (the walker forces promises, so it runs last).
        session$setInputs(string_key = k361Key())
        where <- k361dReportWhere("C2 walker (key in the input store)", bg, "bg")
        expect_true(length(where$found) > 0L)
    }))
})

test_that("K361DIAG C3a: the implementer's harness (launcher keeps the key; progress stand-in made in the test frame)", {
    k361dWithTab(quote({
        k361dRun(session, log)
        expect_identical(unname(k361dMeasure("C3a running", bg, state, session)), c(TRUE, TRUE, TRUE))
        session$setInputs(enrich_cancel = 1)
        expect_identical(unname(k361dMeasure("C3a after cancel", bg, state, session)), c(TRUE, TRUE, TRUE))
        where <- k361dReportWhere("C3a walker", bg, "bg")
        expect_true(length(where$found) > 0L)
    }), keep_key = TRUE, progress_in_frame = TRUE)
})

test_that("K361DIAG C3b: the launcher keeps the key, the progress stand-in is file-level: reachable only while running", {
    k361dWithTab(quote({
        k361dRun(session, log)
        k361dMeasure("C3b running", bg, state, session)
        expect_true(k361Contains(bg))
        session$setInputs(enrich_cancel = 1)
        k361dMeasure("C3b after cancel", bg, state, session)
        expect_false(k361Contains(bg))
    }), keep_key = TRUE, progress_in_frame = FALSE)
})

test_that("K361DIAG C3c: the launcher keeps no key, the progress stand-in is made in the test frame: nothing reachable", {
    k361dWithTab(quote({
        k361dRun(session, log)
        expect_identical(unname(k361dMeasure("C3c running", bg, state, session)), c(FALSE, FALSE, FALSE))
        session$setInputs(enrich_cancel = 1)
        expect_identical(unname(k361dMeasure("C3c after cancel", bg, state, session)), c(FALSE, FALSE, FALSE))
    }), keep_key = FALSE, progress_in_frame = TRUE)
})

test_that("K361DIAG C4: the stored end handler keeps the frame of integrationStringRunBackground (launcher, input) through unforced promises", {
    k361dWithTab(quote({
        k361dRun(session, log)
        k361dReport("C4 running (stock)", "marker_reachable_from_bg", k361dHasMarker(bg))
        expect_true(k361dHasMarker(bg))
        session$setInputs(enrich_cancel = 1)
        k361dReport("C4 after cancel (stock)", "marker_reachable_from_bg", k361dHasMarker(bg))
        expect_false(k361dHasMarker(bg))
    }), marker = TRUE)
    # The same with integrationStringBegin forcing its arguments first.
    stock <- integrationStringBegin
    forcing <- stock
    body(forcing) <- as.call(c(as.name("{"), lapply(names(formals(stock)), function(name) call("force", as.name(name))),
        as.list(body(stock))[-1L]))
    testthat::local_mocked_bindings(integrationStringBegin = forcing, .package = "MultiScholaR")
    k361dWithTab(quote({
        k361dRun(session, log)
        expect_true(bg$active)
        k361dReport("C4 running (Begin forces its arguments)", "marker_reachable_from_bg", k361dHasMarker(bg))
        expect_false(k361dHasMarker(bg))
        session$setInputs(enrich_cancel = 1)
        expect_false(bg$active)
    }), marker = TRUE)
})

# --- Part B: a real session in a real browser ------------------------------------------------------------------------------

k361dAppDir <- function(root, probe) {
    dir <- tempfile("kit361-diag-app-")
    dir.create(dir)
    writeLines(c(
        sprintf("suppressMessages(pkgload::load_all(%s, export_all = TRUE, helpers = FALSE, quiet = TRUE))", deparse(root)),
        sprintf("PROBE <- %s", deparse(probe)),
        "k361dKey <- function() paste(c('kit361-sentinel', 'not-a-real-key', 'Qm3x'), collapse = '-')",
        "k361dHas <- function(x) length(grepRaw(k361dKey(), serialize(x, NULL), fixed = TRUE)) > 0L",
        "k361dLine <- function(...) cat(paste(c(format(Sys.time(), '%H:%M:%OS3'), ...), collapse = '\\t'), '\\n', sep = '', file = PROBE, append = TRUE)",
        sprintf("src <- parse(%s)", deparse(file.path(root, "tests", "testthat", "test-integration-enrichment.R"))),
        "keep <- c('intEnrData', 'intEnrStored', 'intEnrTrainer', 'intEnrProject', 'intEnrModel')",
        "for (e in src) if (is.call(e) && identical(e[[1L]], as.name('<-')) && is.name(e[[2L]]) && as.character(e[[2L]]) %in% keep) eval(e)",
        sprintf("intEnrData <- function() %s", deparse(file.path(root, "tests", "testdata", "integration"))),
        "paths <- intEnrProject(.local_envir = globalenv())",
        "fixture <- intEnrModel(paths, close = FALSE)",
        "k361dLine('app', 'fixture ready')",
        paste0("DELAY <- \"Sys.sleep(12); list(kind = 'refused', class = c('integration_enrichment_service_unreachable', ",
            "'integration_enrichment_refused', 'integration_refused', 'error', 'condition'), message = 'diagnostic refusal (no service was asked)', ",
            "fields = list())\""),
        "options(multischolar.enrichment_background = TRUE, multischolar.background_launcher = function(code, args) {",
        "    k361dLine('launch', identical(code, INTEGRATION_STRING_BACKGROUND_CODE), identical(args$api_key, k361dKey()))",
        "    backgroundTaskStart(DELAY, args)",
        "})",
        "ui <- shiny::fluidPage(shinyjs::useShinyjs(), mod_integration_enrichment_ui('enr'))",
        "server <- function(input, output, session) {",
        "    bus <- do.call(shiny::reactiveValues, omicWorkflowInitialBus(integrationGuiConfig()$shell))",
        "    bus$state_manager <- fixture$manager",
        "    bus$integration_model <- list(reference = fixture$run$reference, status = fixture$run$status)",
        "    mod_integration_enrichment_server('enr', bus, paths)",
        "    shiny::observe({",
        "        v <- input[['enr-string_key']]",
        "        k361dLine('input', identical(v, k361dKey()), identical(v, ''), if (is.character(v)) nchar(v) else NA)",
        "    })",
        "    shiny::observeEvent(input$k361probe, {",
        "        started <- Sys.time()",
        "        has <- tryCatch(k361dHas(session), error = function(e) paste('error:', conditionMessage(e)))",
        "        k361dLine('probe', input$k361probe, identical(shiny::isolate(input[['enr-string_key']]), k361dKey()), has,",
        "            sprintf('%.2f', as.numeric(difftime(Sys.time(), started, units = 'secs'))))",
        "    })",
        "}",
        "shiny::shinyApp(ui, server)"), file.path(dir, "app.R"))
    dir
}

test_that("K361DIAG B: a real session, browser and ExtendedTask: the key leaves the session when the client empties the field", {
    skip_if_no_e2e_browser()
    testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
    root <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
    probe <- tempfile("k361d-probe-", fileext = ".tsv")
    file.create(probe)
    dir <- k361dAppDir(root, probe)
    app <- shinytest2::AppDriver$new(app_dir = dir, name = "kit361-diag", load_timeout = 300000L, timeout = 60000L,
        width = 1400L, height = 1000L)
    withr::defer(try(app$stop(), silent = TRUE))
    lines <- function() readLines(probe, warn = FALSE)
    sent <- "(function(){var v=Shiny.shinyapp.$inputValues;for(var k in v){if(k.indexOf('enr-string_key')===0)return v[k];}return null;})()"
    probeStage <- function(stage) {
        app$set_inputs(k361probe = stage, allow_no_input_binding_ = TRUE, wait_ = FALSE, priority_ = "event")
        tag <- paste0("\tprobe\t", stage, "\t")
        deadline <- Sys.time() + 120
        while (Sys.time() < deadline && !any(grepl(tag, lines(), fixed = TRUE))) Sys.sleep(0.2)
        line <- grep(tag, lines(), fixed = TRUE, value = TRUE)
        k361dReport("B", paste("probe", stage), line)
        fields <- strsplit(line[length(line)], "\t", fixed = TRUE)[[1L]]
        c(input_is_key = fields[[4L]], session_holds_key = fields[[5L]])
    }
    typeKey <- function() {
        app$run_js("var el=document.getElementById('enr-string_key');el.focus();el.value='';")
        app$get_chromote_session()$Input$insertText(text = k361Key())
        app$wait_for_js(sprintf("%s === %s", sent, jsonlite::toJSON(k361Key(), auto_unbox = TRUE)), timeout = 20000L)
    }
    runAndWait <- function() {
        app$click(selector = "#enr-run")
        app$wait_for_js("!!document.getElementById('enr-enrich_cancel')", timeout = 180000L)
        app$wait_for_js(sprintf("%s === ''", sent), timeout = 20000L)
        k361dReport("B", "client field after Run", app$get_js("document.getElementById('enr-string_key').value"))
        k361dReport("B", "Run disabled while running", app$get_js("document.getElementById('enr-run').disabled"))
    }
    app$wait_for_js("(function(){var s=document.getElementById('enr-view');return !!(s&&s.options&&s.options.length>0);})()",
        timeout = 240000L)
    app$set_inputs(`enr-view` = "proteomics", wait_ = FALSE)
    app$wait_for_js("(function(){var s=document.getElementById('enr-database');return !!(s&&s.value==='string');})()",
        timeout = 60000L)
    # S0: the positive control: the typed key is in the session's input, and the probe finds it.
    typeKey()
    s0 <- probeStage("S0-typed")
    expect_identical(unname(s0), c("TRUE", "TRUE"))
    # Run 1, then Cancel.
    runAndWait()
    s1 <- probeStage("S1-running")
    expect_identical(unname(s1), c("FALSE", "FALSE"))
    app$click(selector = "#enr-enrich_cancel")
    app$wait_for_js("!!document.getElementById('shiny-notification-enrich_cancelled')", timeout = 30000L)
    s2 <- probeStage("S2-cancelled")
    expect_identical(unname(s2), c("FALSE", "FALSE"))
    k361dReport("B", "Run enabled after cancel", !isTRUE(app$get_js("document.getElementById('enr-run').disabled")))
    # Run 2, then the second Cancel button.
    typeKey()
    runAndWait()
    s3 <- probeStage("S3-running-2")
    expect_identical(unname(s3), c("FALSE", "FALSE"))
    app$click(selector = "#enr-enrich_cancel")
    cancelled2 <- tryCatch({
        app$wait_for_js("!!document.getElementById('shiny-notification-enrich_cancelled')", timeout = 30000L)
        TRUE
    }, error = function(e) FALSE)
    k361dReport("B", "second Cancel button ends the task", cancelled2)
    s4 <- probeStage("S4-cancelled-2")
    expect_identical(unname(s4), c("FALSE", "FALSE"))
    # Run 3: the child ends by itself with a plain refusal (12 s).
    if (!cancelled2) {
        app$wait_for_js("!document.getElementById('enr-enrich_cancel')", timeout = 60000L)
    }
    typeKey()
    runAndWait()
    app$wait_for_js("!document.getElementById('enr-enrich_cancel') && !document.getElementById('enr-run').disabled",
        timeout = 90000L)
    k361dReport("B", "result text after the child's refusal",
        substr(app$get_js("document.querySelector('[data-testid=\"integration-enrichment-result\"]').innerText"), 1L, 160L))
    s5 <- probeStage("S5-refused")
    expect_identical(unname(s5), c("FALSE", "FALSE"))
    for (line in lines()) k361dReport("B", "timeline", line)
    logs <- tryCatch(as.data.frame(app$get_logs()), error = function(e) NULL)
    if (!is.null(logs)) {
        hits <- grepl(k361Key(), logs$message, fixed = TRUE)
        k361dReport("B", "log lines", nrow(logs))
        k361dReport("B", "log locations", paste(names(table(logs$location)), table(logs$location), sep = "=", collapse = " "))
        k361dReport("B", "log lines holding the key, by location", if (any(hits)) paste(names(table(logs$location[hits])),
            table(logs$location[hits]), sep = "=", collapse = " ") else "none")
        expect_false(any(hits & logs$location == "shiny"))
    }
})
