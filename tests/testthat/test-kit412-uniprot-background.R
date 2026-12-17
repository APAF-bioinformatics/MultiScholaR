# KIT-412: the UniProt lookup at Save Design runs as a cancellable background task on a cache miss.
# Fakes replace the child launcher (`multischolar.background_launcher`) for the Shiny tests; the lifecycle tests start
# real child R processes with a base-R body (the package under test is not loaded in the child).

library(testthat)

k412Table <- function(n = 2L) {
    table <- data.frame(Entry = sprintf("P%05d", seq_len(n)), gene_names = sprintf("G%d", seq_len(n)), stringsAsFactors = FALSE)
    attr(table, "organism_term") <- "taxonomy_id"  # KIT-444: a table fetched with the current query
    table
}

#' A fake task: never alive when `alive` is FALSE; `collect` returns `outcome`; counts its cancels.
k412FakeTask <- function(alive = TRUE, outcome = list(status = "cancelled")) {
    state <- new.env(parent = emptyenv())
    state$cancels <- 0L
    state$cleanups <- 0L
    state$args <- NULL
    task <- list(
        is_alive = function() alive,
        progress = function() NULL,
        collect = function() outcome,
        cancel = function() { state$cancels <- state$cancels + 1L; invisible(NULL) },
        cleanup = function() { state$cleanups <- state$cleanups + 1L; invisible(NULL) })
    list(task = task, state = state)
}

#' One Save Design call on the background route with a fake launcher; mocks the record, the modal and the notices.
k412Setup <- function(env = parent.frame(), fake = k412FakeTask()) {
    log <- new.env(parent = emptyenv())
    log$modals <- list()
    log$notes <- list()
    log$removed_modal <- 0L
    log$rows <- list()
    log$full_calls <- 0L
    log$launched <- list()
    testthat::local_mocked_bindings(
        showModal = function(ui, ...) { log$modals[[length(log$modals) + 1L]] <- as.character(ui); invisible(NULL) },
        removeModal = function(...) { log$removed_modal <- log$removed_modal + 1L; invisible(NULL) },
        showNotification = function(ui, action = NULL, duration = 5, closeButton = TRUE, id = NULL, type = "default",
            session = NULL) {
            log$notes[[length(log$notes) + 1L]] <- list(text = paste(as.character(ui), collapse = " "), id = id,
                type = type, duration = duration)
            invisible(id)
        },
        removeNotification = function(id, session = NULL) invisible(NULL),
        .package = "shiny", .env = env)
    testthat::local_mocked_bindings(
        readDIAAnnotationIdentifiers = function(manager, reference, column) data.frame(Protein.Group = c("P00001", "P00002")),
        getUniprotAnnotationsFull = function(...) { log$full_calls <- log$full_calls + 1L; k412Table() },
        getDIAActiveManager = function() "owner",
        usesDIAReferenceStates = function(manager) TRUE,
        uniprotRecordRows = function() length(log$rows),
        recordWorkflowExternalResource = function(manager, service, release, release_kind, query_date = Sys.time(),
            query_summary = NULL, ...) {
            log$rows[[length(log$rows) + 1L]] <- list(service = service, release = release, kind = release_kind,
                summary = query_summary)
            invisible(NULL)
        },
        .env = env)
    withr::local_options(multischolar.uniprot_background = TRUE,
        multischolar.background_launcher = function(code, args) {
            log$launched[[length(log$launched) + 1L]] <- list(code = code, args = args)
            fake$task
        }, .local_envir = env)
    log$fake <- fake
    log$workflow_data <- new.env(parent = emptyenv())
    log$workflow_data$state_manager <- "manager"
    log$workflow_data$data_cln <- "reference"
    log$workflow_data$column_mapping <- list(protein_col = "Protein.Group")
    log$workflow_data$taxon_id <- 9606
    log$workflow_data$tab_status <- list(design_matrix = "pending")
    log$paths <- list(results_dir = withr::local_tempdir(.local_envir = env), source_dir = NULL)
    log$session <- shiny::MockShinySession$new()
    log$qc <- 0L
    log$run <- function() {
        shiny::withReactiveDomain(log$session, completeProtDesignPostCheckpoint(log$workflow_data, log$paths,
            log$session, qcTrigger = function(value) log$qc <- log$qc + 1L, successMessage = "saved"))
    }
    log
}

test_that("KIT-412 (1): a cold-cache lookup is not run inside the Save Design flush", {
    log <- k412Setup()
    pending <- utils::capture.output(result <- log$run())
    expect_identical(log$full_calls, 0L)
    expect_s3_class(result, "prot_design_uniprot_pending")
    expect_length(log$launched, 1L)
    expect_true(log$session$userData$prot_design_uniprot$active)
    expect_identical(log$workflow_data$tab_status$design_matrix, "pending")
})

test_that("KIT-412 (2): the window holds a Cancel button with a fixed id", {
    log <- k412Setup()
    utils::capture.output(log$run())
    expect_length(log$modals, 1L)
    expect_match(log$modals[[1L]], "uniprot_cancel", fixed = TRUE)
    expect_match(gsub("\\s+", " ", log$modals[[1L]]), "Cancel", fixed = TRUE)
})

test_that("KIT-412 (3): a cancel leaves no table, one failed row, the cancel notice, and the design saved", {
    log <- k412Setup()
    utils::capture.output(pending <- log$run())
    ran_after <- 0L
    afterProtDesignPostCheckpoint(pending, function() ran_after <<- ran_after + 1L)
    expect_identical(ran_after, 0L)
    log$workflow_data$uniprot_dat_cln <- k412Table()
    utils::capture.output(shiny::withReactiveDomain(log$session, cancelProtDesignUniprot(log$session)))
    expect_identical(log$fake$state$cancels, 1L)
    expect_null(log$workflow_data$uniprot_dat_cln)
    expect_gte(log$removed_modal, 1L)
    expect_length(log$rows, 1L)
    expect_identical(log$rows[[1L]]$service, "uniprot")
    expect_identical(log$rows[[1L]]$kind, "failed")
    expect_identical(log$rows[[1L]]$summary, "annotation not completed: the lookup was cancelled by the user")
    cancel <- Filter(function(note) identical(note$id, "prot_uniprot_annotation"), log$notes)
    expect_length(cancel, 1L)
    expect_match(cancel[[1L]]$text, "The UniProt lookup was cancelled.", fixed = TRUE)
    expect_null(cancel[[1L]]$duration)
    expect_identical(log$qc, 1L)
    expect_identical(log$workflow_data$tab_status$design_matrix, "complete")
    expect_identical(ran_after, 1L)
    # A second cancel, or a late result of the cancelled lookup, is a no-op.
    utils::capture.output(cancelProtDesignUniprot(log$session))
    expect_null(log$session$userData$prot_design_uniprot$handler)
    expect_length(log$rows, 1L)
    expect_identical(log$qc, 1L)
    expect_false(log$session$userData$prot_design_uniprot$active)
})

test_that("KIT-412 (3b): a truncated, empty or other-setting cache file is not a hit", {
    dir <- withr::local_tempdir()
    file <- file.path(dir, "uniprot_annotations.RDS")
    expect_identical(uniprotCacheStatus(file)$status, "absent")
    saveRDS(k412Table(), file)
    expect_identical(uniprotCacheStatus(file)$status, "hit")
    expect_identical(uniprotCacheStatus(file, organism_filter = FALSE)$status, "other_filter")
    bytes <- readBin(file, "raw", file.size(file))
    writeBin(bytes[seq_len(max(1L, length(bytes) %/% 2L))], file)
    expect_identical(uniprotCacheStatus(file)$status, "unusable")
    saveRDS(k412Table(0L), file)
    expect_identical(uniprotCacheStatus(file)$status, "unusable")
})

test_that("KIT-412: a usable cache goes to the in-process path, not to the background", {
    log <- k412Setup()
    cache <- protDesignUniprotCacheDir(log$paths$results_dir)
    dir.create(cache, recursive = TRUE)
    saveRDS(k412Table(), file.path(cache, "uniprot_annotations.RDS"))
    expect_null(prepareProtDesignUniprotBackground(log$workflow_data, log$paths))
    unlink(file.path(cache, "uniprot_annotations.RDS"))
    expect_false(is.null(prepareProtDesignUniprotBackground(log$workflow_data, log$paths)))
    # Without the seam, test mode and a stopped application stay in process.
    withr::local_options(multischolar.uniprot_background = FALSE)
    expect_null(prepareProtDesignUniprotBackground(log$workflow_data, log$paths))
})

test_that("KIT-412: the end of the lookup runs the callers' continuation after the notices, once", {
    log <- k412Setup()
    utils::capture.output(pending <- log$run())
    order <- character()
    afterProtDesignPostCheckpoint(pending, function() order <<- c(order, "after"))
    state <- log$session$userData$prot_design_uniprot
    value <- list(table = k412Table(), last_condition = NULL, rows = list(
        list(release = "2026_01", kind = "header", summary = "annotated 2 of 2")), error = NULL)
    utils::capture.output(shiny::withReactiveDomain(log$session,
        state$handler(list(status = "ok", value = value))))
    expect_identical(order, "after")
    expect_identical(nrow(log$workflow_data$uniprot_dat_cln), 2L)
    expect_identical(log$rows[[1L]]$summary, "annotated 2 of 2")
    texts <- vapply(log$notes, function(note) note$text, "")
    expect_lt(match("UniProt annotations retrieved successfully.", texts), match("saved", texts))
    expect_identical(log$fake$state$cleanups, 1L)
    # After the end the pending object runs a continuation at once.
    afterProtDesignPostCheckpoint(pending, function() order <<- c(order, "late"))
    expect_identical(order, c("after", "late"))
})

test_that("KIT-412: a task that ended without a result gives the failure notice and a failed row, not a table", {
    log <- k412Setup()
    utils::capture.output(log$run())
    state <- log$session$userData$prot_design_uniprot
    utils::capture.output(shiny::withReactiveDomain(log$session,
        state$handler(list(status = "crashed", message = "the background task ended without a result"))))
    expect_null(log$workflow_data$uniprot_dat_cln)
    expect_identical(log$rows[[1L]]$kind, "failed")
    warn <- Filter(function(note) identical(note$id, "prot_uniprot_annotation"), log$notes)
    expect_length(warn, 1L)
    expect_match(warn[[1L]]$text, "was not retrieved: the lookup stopped before it finished", fixed = TRUE)
    expect_false(grepl("retrieved but could not be processed", warn[[1L]]$text, fixed = TRUE))
    expect_identical(log$workflow_data$tab_status$design_matrix, "complete")
})

test_that("KIT-412 (I412-01): the end of a lookup on a real reactive bus sets the status and runs the continuation", {
    done <- k412FakeTask(alive = FALSE, outcome = list(status = "ok", value = list(table = k412Table(),
        last_condition = NULL, rows = list(), error = NULL)))
    log <- k412Setup(fake = done)
    bus <- shiny::reactiveValues(state_manager = "manager", data_cln = "reference",
        column_mapping = list(protein_col = "Protein.Group"), taxon_id = 9606,
        tab_status = list(design_matrix = "pending"), uniprot_dat_cln = NULL)
    trigger <- shiny::reactiveVal(FALSE)
    ran <- 0L
    # Started inside isolate(), as an observer would; the end then arrives from the promise with no reactive context.
    utils::capture.output(pending <- shiny::isolate(shiny::withReactiveDomain(log$session,
        completeProtDesignPostCheckpoint(bus, log$paths, log$session, qcTrigger = trigger, successMessage = "saved"))))
    shiny::isolate(afterProtDesignPostCheckpoint(pending, function() ran <<- ran + 1L))
    deadline <- Sys.time() + 20
    while (!identical(shiny::isolate(bus$tab_status$design_matrix), "complete") && Sys.time() < deadline) {
        later::run_now(0.1)
        log$session$flushReact()
    }
    expect_identical(shiny::isolate(bus$tab_status$design_matrix), "complete")
    expect_identical(nrow(shiny::isolate(bus$uniprot_dat_cln)), 2L)
    expect_true(shiny::isolate(trigger()))
    expect_identical(ran, 1L)
    texts <- vapply(log$notes, function(note) note$text, "")
    expect_true("saved" %in% texts)
})

test_that("KIT-412 (I412-02): a child that cannot start gives one in-process lookup, no error", {
    log <- k412Setup()
    withr::local_options(multischolar.background_launcher = function(code, args) stop("cannot start"))
    utils::capture.output(result <- log$run())
    expect_false(inherits(result, "prot_design_uniprot_pending"))
    expect_identical(log$full_calls, 1L)
    expect_false(log$session$userData$prot_design_uniprot$active)
    expect_identical(log$workflow_data$tab_status$design_matrix, "complete")
})

test_that("KIT-412 (I412-04, R412-11): a condition crosses as an allowlist: class, redacted message, atomic fields of any length", {
    cnd <- structure(class = c("my_class", "error", "condition"), list(message = "secret-token failed", call = quote(f(x)),
        reason = "request_failed", n = 2L, trace = list(1, 2), parent = simpleError("p"), request = new.env(),
        vec = c("a", "b")))
    plain <- backgroundPlainCondition(cnd, function(x) sub("secret-token", "<redacted>", x))
    expect_identical(plain$message, "<redacted> failed")
    expect_identical(names(plain$fields), c("reason", "n", "vec"))
    rebuilt <- backgroundRebuildCondition(unserialize(serialize(plain, NULL)))
    expect_identical(class(rebuilt), class(cnd))
    expect_identical(conditionMessage(rebuilt), "<redacted> failed")
    expect_identical(rebuilt$reason, "request_failed")
    expect_identical(rebuilt$vec, c("a", "b"))
    expect_null(rebuilt$trace)
    expect_null(rebuilt$parent)
})

test_that("KIT-412: the task runs through the session's ExtendedTask and its end reaches the handler", {
    done <- k412FakeTask(alive = FALSE, outcome = list(status = "ok", value = list(table = k412Table(),
        last_condition = NULL, rows = list(), error = NULL)))
    log <- k412Setup(fake = done)
    utils::capture.output(log$run())
    deadline <- Sys.time() + 20
    while (is.null(log$workflow_data$uniprot_dat_cln) && Sys.time() < deadline) {
        later::run_now(0.1)
        log$session$flushReact()
    }
    expect_identical(nrow(log$workflow_data$uniprot_dat_cln), 2L)
    expect_identical(log$workflow_data$tab_status$design_matrix, "complete")
})

k412FlagTask <- function(flag, outcome) {
    made <- k412FakeTask(outcome = outcome)
    made$task$is_alive <- function() flag$alive
    made
}

test_that("KIT-412 (I412-03, R412-13): the result of an older lookup never reaches the newer lookup's handler", {
    log <- k412Setup()
    flag1 <- new.env(); flag1$alive <- TRUE
    flag2 <- new.env(); flag2$alive <- TRUE
    ok <- list(status = "ok", value = list(table = k412Table(), last_condition = NULL, error = NULL,
        rows = list(list(release = "2026_01", kind = "header", summary = "annotated 2 of 2"))))
    made <- list(k412FlagTask(flag1, list(status = "crashed", message = "old")), k412FlagTask(flag2, ok))
    launches <- 0L
    withr::local_options(multischolar.background_launcher = function(code, args) {
        launches <<- launches + 1L
        made[[launches]]$task
    })
    pump <- function(done) {
        deadline <- Sys.time() + 20
        while (!done() && Sys.time() < deadline) { later::run_now(0.1); log$session$flushReact() }
    }
    utils::capture.output(log$run())
    utils::capture.output(shiny::withReactiveDomain(log$session, cancelProtDesignUniprot(log$session)))
    expect_length(log$rows, 1L)
    # Lookup 2 starts while lookup 1's task is still running in the ExtendedTask: its invocation is queued.
    utils::capture.output(pending2 <- log$run())
    expect_identical(launches, 2L)
    expect_true(log$session$userData$prot_design_uniprot$active)
    # Lookup 1's task ends: its result must not be taken by lookup 2.
    flag1$alive <- FALSE
    pump(function() made[[1L]]$state$cleanups >= 2L)
    expect_identical(made[[1L]]$state$cleanups, 2L)
    expect_length(log$rows, 1L)
    expect_false(isTRUE(pending2$done))
    expect_true(log$session$userData$prot_design_uniprot$active)
    # Lookup 2's own task ends: its handler runs once, with its own outcome.
    flag2$alive <- FALSE
    pump(function() isTRUE(pending2$done))
    expect_true(pending2$done)
    expect_length(log$rows, 2L)
    expect_identical(log$rows[[2L]]$summary, "annotated 2 of 2")
    expect_identical(nrow(log$workflow_data$uniprot_dat_cln), 2L)
})

test_that("KIT-412: the arguments of the task are plain data", {
    log <- k412Setup()
    prepared <- prepareProtDesignUniprotBackground(log$workflow_data, log$paths)
    walk <- function(x) {
        expect_false(is.environment(x))
        expect_false(isS4(x))
        expect_false(is.function(x))
        expect_false(inherits(x, c("reactivevalues", "reactiveExpr", "R6")))
        if (is.list(x)) for (item in x) walk(item)
    }
    walk(prepared$args)
    expect_named(prepared$args, c("identifiers", "proteinColumn", "cacheDir", "taxonId", "organismFilter"))
})

# --- parity of the split with the in-process retrieval ------------------------------------------------------------------

k412Condition <- function(class, ...) structure(class = c(class, "warning", "condition"),
    list(message = "m", call = NULL, ...))

k412Outcomes <- function() list(
    success = function(record) {
        record(NA_character_, "header", "annotated 2 of 2")
        k412Table()
    },
    empty = function(record) {
        record(NA_character_, "failed", "annotation failed: UniProt could not be reached; 0 of 2 accessions annotated")
        warning(k412Condition("prot_annotation_uniprot_empty", reason = "request_failed", requested = 2L,
            detail = "Could not resolve host", statuses = integer(0)))
        createEmptyUniprotTable()
    },
    incomplete = function(record) {
        record(NA_character_, "failed", "annotation incomplete: 1 of 2 requests failed")
        warning(k412Condition("prot_annotation_uniprot_incomplete", reason = "request_failed", requests_total = 2L,
            requests_failed = 1L, statuses = c(429L, 503L)))
        k412Table()
    },
    service_status = function(record) {
        record(NA_character_, "failed", "annotation failed: UniProt answered with an error; 0 of 5 accessions annotated")
        warning(k412Condition("prot_annotation_uniprot_empty", reason = "service_status", requested = 5L,
            requests_total = 5L, requests_failed = 3L, requests_not_sent = 0L, detail = NA_character_,
            statuses = c(429L, 503L)))
        createEmptyUniprotTable()
    },
    failed = function(record) {
        record(NA_character_, "failed", "annotation failed after retrieval: the answer could not be processed")
        stop(markUniprotRecorded(simpleError("boom"), "processing_failed", list(detail = "boom")))
    })

test_that("KIT-412 (4): the split gives the same table, attributes, rows and error as the in-process retrieval", {
    run <- function(outcome, split, sourceDir = NULL) {
        rows <- list()
        testthat::local_mocked_bindings(
            readDIAAnnotationIdentifiers = function(manager, reference, column) data.frame(Protein.Group = c("P00001", "P00002")),
            getDIAActiveManager = function() "owner",
            usesDIAReferenceStates = function(manager) TRUE,
            uniprotRecordRows = function() length(rows),
            recordWorkflowExternalResource = function(manager, service, release, release_kind, query_date = Sys.time(),
                query_summary = NULL, ...) {
                rows[[length(rows) + 1L]] <<- list(release = release, kind = release_kind, summary = query_summary)
                invisible(NULL)
            },
            getUniprotAnnotationsFull = function(...) outcome(recordUniprotOutcome))
        resultsDir <- withr::local_tempdir()
        args <- list(identifiers = data.frame(Protein.Group = c("P00001", "P00002")), proteinColumn = "Protein.Group",
            cacheDir = protDesignUniprotCacheDir(resultsDir), taxonId = 9606, organismFilter = TRUE)
        lookup <- NULL
        if (split) {
            body <- suppressWarnings(uniprotBackgroundBody(args))
            expect_length(rows, 0L)
            lookup <- uniprotBackgroundLookup(list(status = "ok", value = unserialize(serialize(body, NULL))))
        }
        value <- tryCatch(suppressWarnings(retrieveProtDesignUniprotAnnotations("manager", "reference",
            "Protein.Group", 9606, resultsDir = resultsDir, sourceDir = sourceDir, lookup = lookup)),
            error = function(e) e)
        list(value = value, rows = rows)
    }
    for (name in names(k412Outcomes())) {
        outcome <- k412Outcomes()[[name]]
        direct <- run(outcome, split = FALSE)
        split <- run(outcome, split = TRUE)
        expect_identical(split$rows, direct$rows, info = name)
        if (inherits(direct$value, "error")) {
            expect_identical(class(split$value), class(direct$value), info = name)
            expect_identical(conditionMessage(split$value), conditionMessage(direct$value), info = name)
            expect_identical(split$value$reason, direct$value$reason, info = name)
            expect_identical(split$value$detail, direct$value$detail, info = name)
        } else {
            expect_identical(split$value, direct$value, info = name)
            expect_identical(attr(split$value, "annotation_outcome"), attr(direct$value, "annotation_outcome"), info = name)
        }
    }
    # The statuses of a refused request reach the notice whole, on both routes (R412-11).
    for (name in c("service_status", "incomplete")) {
        direct <- run(k412Outcomes()[[name]], split = FALSE)
        split <- run(k412Outcomes()[[name]], split = TRUE)
        expect_identical(attr(split$value, "annotation_outcome")$statuses, c(429L, 503L), info = name)
    }
    split <- run(k412Outcomes()$service_status, split = TRUE)
    expect_match(uniprotAnnotationNotice(attr(split$value, "annotation_outcome")), "(status 429, 503) for 3 of 5 requests",
        fixed = TRUE)
    # The save to the scripts folder fails after a retrieval that wrote a row: one more failed row, the same error.
    missing <- file.path(withr::local_tempdir(), "no", "such", "folder")
    direct <- run(k412Outcomes()$success, split = FALSE, sourceDir = missing)
    split <- run(k412Outcomes()$success, split = TRUE, sourceDir = missing)
    expect_s3_class(direct$value, "prot_annotation_uniprot_recorded")
    expect_identical(split$rows, direct$rows)
    expect_length(direct$rows, 2L)
    expect_identical(split$value$stage, "save")
})

test_that("KIT-412: the record sink collects rows in the child and writes nothing", {
    rows <- list()
    withr::local_options(multischolar.uniprot_record_sink = function(release, kind, summary) {
        rows[[length(rows) + 1L]] <<- list(release, kind, summary)
    })
    recordUniprotOutcome("r", "header", "s")
    expect_length(rows, 1L)
})

# --- the helper over real child processes (base-R bodies) ----------------------------------------------------------------

k412Wait <- function(task, seconds = 60) {
    deadline <- Sys.time() + seconds
    while (task$is_alive() && Sys.time() < deadline) Sys.sleep(0.05)
    expect_false(task$is_alive())
}

test_that("KIT-412 lifecycle: a child finishes, errors, and is killed", {
    skip_on_cran()
    done <- backgroundTaskStart("args$x + 1", list(x = 41))
    k412Wait(done)
    expect_identical(done$collect(), list(status = "ok", value = 42))
    done$cleanup()
    expect_false(dir.exists(done$dir))

    failing <- backgroundTaskStart("stop('boom')", list())
    k412Wait(failing)
    outcome <- failing$collect()
    expect_identical(outcome$status, "error")
    expect_match(outcome$message, "boom", fixed = TRUE)
    failing$cleanup()

    killed <- backgroundTaskStart("Sys.sleep(120)", list())
    expect_true(killed$is_alive())
    killed$cancel()
    k412Wait(killed, 20)
    expect_identical(killed$collect(), list(status = "cancelled"))
    expect_false(file.exists(file.path(killed$dir, "result.rds")))
    killed$cleanup()
    expect_false(dir.exists(killed$dir))

    crashed <- backgroundTaskStart("quit(save = 'no', status = 3)", list())
    k412Wait(crashed)
    expect_identical(crashed$collect()$status, "crashed")
    crashed$cleanup()
})

test_that("KIT-412 lifecycle: a payload above the pipe buffer arrives whole, with the progress record", {
    skip_on_cran()
    task <- backgroundTaskStart("progress(2, 5); length(args$x)", list(x = raw(3e6)))
    k412Wait(task)
    expect_identical(task$collect(), list(status = "ok", value = 3000000L))
    expect_identical(task$progress(), list(current = 2, total = 5))
    task$cleanup()
})

test_that("KIT-412 lifecycle (R412-18): starting a child logs no warning about its input, and the input is closed", {
    skip_on_cran()
    warned <- character()
    testthat::local_mocked_bindings(log_warn = function(...) {
        warned <<- c(warned, paste(..., collapse = " "))
        invisible(NULL)
    })
    task <- backgroundTaskStart("args$x + 1", list(x = 41))
    k412Wait(task)
    expect_identical(task$collect(), list(status = "ok", value = 42))
    task$cleanup()
    expect_identical(warned, character())
})

test_that("KIT-412 lifecycle: the child does not see STRING_API_KEY, and the promise resolves with the outcome", {
    skip_on_cran()
    withr::local_envvar(STRING_API_KEY = "k412-secret", K412_OTHER = "kept")
    task <- backgroundTaskStart("c(Sys.getenv('STRING_API_KEY', unset = '<unset>'), Sys.getenv('K412_OTHER'))", list())
    resolved <- NULL
    promises::then(backgroundTaskPromise(task, interval = 0.05), function(value) resolved <<- value)
    deadline <- Sys.time() + 60
    while (is.null(resolved) && Sys.time() < deadline) later::run_now(0.1)
    expect_identical(resolved, list(status = "ok", value = c("<unset>", "kept")))
    task$cleanup()
})

test_that("KIT-412 lifecycle: the session ending during a lookup kills the child and removes its folder", {
    skip_on_cran()
    started <- NULL
    log <- k412Setup()
    withr::local_options(multischolar.background_launcher = function(code, args) {
        started <<- backgroundTaskStart("Sys.sleep(120)", list())
        started
    })
    utils::capture.output(log$run())
    expect_false(is.null(started))
    expect_true(started$is_alive())
    log$session$close()
    k412Wait(started, 20)
    expect_false(dir.exists(started$dir))
})
