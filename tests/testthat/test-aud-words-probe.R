say <- function(...) cat("AUD ", sprintf(...), "\n", sep = "", file = stderr())

test_that("aud d: reading the recorded method on a real adapter", {
    build <- function(rep_n) {
        object <- makeWorkflowCheckpointProtein(readWorkflowCheckpointRecipe("small"))
        t <- object@protein_quant_table
        big <- do.call(rbind, lapply(seq_len(rep_n), function(i) { x <- t; x[[1L]] <- paste0(x[[1L]], "_", i); x }))
        object@protein_quant_table <- big
        root <- withr::local_tempdir(.local_envir = parent.frame())
        store <- newWorkflowEntityStore(root, basename(root), "LFQ")
        m <- newDIAStateAdapter(store, WorkflowState$new(audit_enabled = FALSE))
        m$.context$reference_states <- TRUE
        for (s in c("protein_s4_initial", "protein_accession_cleaned", "protein_intensity_filtered"))
            m$saveState(s, object, list(), "fixture")
        list(m = m, object = object, rows = nrow(big), cols = ncol(big))
    }
    run <- function(b, state, config) {
        m <- b$m
        data <- shiny::reactiveValues(state_manager = m, state_update_trigger = 0L,
            tab_status = list(design_matrix = "complete", quality_control = "pending"), filtering_progress = NULL)
        res <- NULL
        shiny::testServer(registerProtQcPage, args = list(workflow_data = data, toggle = function(...) NULL), {
            session$flushReact()
            m$saveState(state, b$object, config, "fixture")
            a <- diaStateOwnership(m); g0 <- sum(gc(reset = TRUE)[, 2]); t0 <- proc.time()[[3]]
            data$state_update_trigger <- 1L
            session$flushReact()
            t1 <- proc.time()[[3]]; g1 <- sum(gc()[, 6]); z <- diaStateOwnership(m)
            res <<- list(full = z$full_reads - a$full_reads, hyd = z$hydrates - a$hydrates, sec = t1 - t0, mb = g1 - g0,
                head = if (state == "duplicates_removed") gsub("<[^>]+>|\\s+", " ", paste(as.character(output[["protein_qc-duplicate_removal-card_head"]]), collapse = " ")))
        })
        res
    }
    for (n in c(1L, 2000L)) {
        b <- build(n)
        r0 <- run(b, "protein_replicate_filtered", list())
        say("control state n=%d rows=%d cols=%d full_reads=%d hydrates=%d sec=%.2f MB=%.0f", n, b$rows, b$cols, r0$full, r0$hyd, r0$sec, r0$mb)
        b <- build(n)
        r <- run(b, "duplicates_removed", list(aggregation_method = "mean"))
        say("dedup state n=%d full_reads=%d hydrates=%d sec=%.2f MB=%.0f head=%s", n, r$full, r$hyd, r$sec, r$mb, r$head)
        t0 <- proc.time()[[3]]; h0 <- diaStateOwnership(b$m)
        v <- readDIAStateMetadata(b$m, getDIAStateReference(b$m, "duplicates_removed"))$config$aggregation_method
        say("metadata read: %s sec=%.3f full_reads=%d", v, proc.time()[[3]] - t0, diaStateOwnership(b$m)$full_reads - h0$full_reads)
    }
    expect_true(TRUE)
})

test_that("aud a: DPC without an engine", {
    testthat::local_mocked_bindings(limpaDpcEngineChoices = function(...) character())
    box <- new.env(); box$states <- c("raw_data_s4", "log2_matrix")
    txt <- function(v) gsub("\\s+", " ", gsub("<[^>]+>", " ", paste(unlist(lapply(v, as.character)), collapse = " ")))
    data <- shiny::reactiveValues(state_manager = list(workflow_type = "DIA_LIMPA", getHistory = function() as.list(box$states)),
        state_update_trigger = 0L, tab_status = list(design_matrix = "complete", quality_control = "pending"), filtering_progress = NULL)
    shiny::testServer(registerProtQcPage, args = list(workflow_data = data, toggle = function(...) NULL), {
        session$flushReact()
        say("dpc bar: %s", txt(output[["protein_qc-dpc_quant-bar_status"]]))
        say("dpc why: %s", txt(output[["protein_qc-dpc_quant-apply_protein_dpc_quant_why"]]))
        say("card: %s", txt(output[["protein_qc-dpc_quant-card_head"]]))
        box$states <- c(box$states, "protein_dpc_quant"); data$state_update_trigger <- 1L; session$flushReact()
        box$states <- setdiff(box$states, "protein_dpc_quant"); data$state_update_trigger <- 2L; session$flushReact()
        say("dpc bar undone: %s", txt(output[["protein_qc-dpc_quant-bar_status"]]))
    })
    for (x in c("ctrl minus treat: no sample is in group ctrl any more.", "s1 has no group", "limpa is missing"))
        say("start: %s", omicSentenceStart(x))
    expect_true(TRUE)
})

test_that("aud e: how a run script ends", {
    dir <- withr::local_tempdir()
    check <- normalizePath(testthat::test_path("ux-layout-run-check.R"))
    cases <- c(pass = "test_that('a', expect_true(TRUE))", fail = "test_that('a', expect_true(FALSE))",
        error = "test_that('a', stop('x'))", error_then_warning = "test_that('a', { on.exit(warning('late')); stop('x') })",
        outside = "stop('outside a test')", none = "x <- 1", skipped = "test_that('a', skip('s'))",
        fail_then_ok = "test_that('a', { expect_true(FALSE); expect_true(TRUE) })")
    for (n in names(cases)) {
        d <- file.path(dir, n); dir.create(d); writeLines(cases[[n]], file.path(d, "test-x.R"))
        s <- file.path(d, "run.R")
        writeLines(c("library(testthat)", sprintf("result <- testthat::test_dir(%s, stop_on_failure = FALSE, reporter = 'silent')", deparse(d)),
            sprintf("source(%s)", deparse(check)), "uxRunEnd(result)"), s)
        st <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), s, stdout = FALSE, stderr = FALSE))
        say("run end %s: status %d", n, st)
    }
    say("dev package here: %s", tryCatch(pkgload::is_dev_package("MultiScholaR"), error = conditionMessage))
    expect_true(TRUE)
})

test_that("aud 2d: what the word test finds", {
    for (e in as.list(parse(testthat::test_path("test-ux-words.R"), keep.source = TRUE)))
        if (!grepl("^test_that", deparse(e)[1L])) eval(e, environment())
    root <- withr::local_tempdir(); dir.create(file.path(root, "R")); dir.create(file.path(root, "inst", "reports"), recursive = TRUE)
    bad <- c(notify = "f <- function() shiny::showNotification('The S4 object is ready')",
        stop = "f <- function() stop('No native session here')", abort = "f <- function() cli::cli_abort('The legacy file is old')",
        raw = "f <- function() shiny::p(r\"(A regex pattern)\")", ticket = "f <- function() shiny::p('See KIT-123 for more')",
        named = "x <- c(a = 'press commit now')", split = "f <- function() shiny::p(paste('The S4', 'object'))",
        checkpoint = "f <- function() shiny::p('A checkpoint of it')", single = "f <- function() shiny::h4('Checkpoint')",
        lower = "f <- function() stop('current_s4_object does not match assay_names')",
        caps = "f <- function() shiny::p('Copied to CHECKPOINT folder')", console = "f <- function() message('S4 object made')")
    for (n in names(bad)) {
        unlink(list.files(file.path(root, "R"), full.names = TRUE)); writeLines(bad[[n]], file.path(root, "R", "a.R"))
        r <- tryCatch(NROW(uxWordsFound(root)), error = function(e) paste("error", conditionMessage(e)))
        say("word %s: found %s", n, r)
    }
    unlink(list.files(file.path(root, "R"), full.names = TRUE)); writeLines("f <- function() cli::cli_abort('The legacy file is old')", file.path(root, "R", "utils_workflow_dia_x.R"))
    say("word store abort: found %s", tryCatch(NROW(uxWordsFound(root)), error = conditionMessage))
    writeLines(c("# T", "The S4 object is here."), file.path(root, "inst", "reports", "x.Rmd"))
    say("word report prose: found %s", tryCatch(NROW(uxWordsFound(root)), error = conditionMessage))
    expect_true(TRUE)
})
