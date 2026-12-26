# Once a second normalisation, or a correlation filter applied or skipped again, has replaced the table in use, the
# later steps are set back as after an Undo. The tab is the real one (`mod_omic_norm_server`), in process and with the
# worker, on the KIT-172 lipid fixture.

library(testthat)

norm2Omic <- function(class) c(lipid = "lipidomics", metab = "metabolomics")[[class]]

norm2PreNorm <- function(root, values, class) {
    fixture <- kit172Owner(root, kit172Object(values, class), class)
    binding <- kit172Binding(class)
    kit172Quiet({
        runWorkflowOmicsReferenceIntensityFilter(binding, fixture$owner, 1, 0.5, fixture$workflow$config_list)
        commitWorkflowOmicsStoreStep(fixture$owner, paste0(binding$prefix, "_qc_finalize"), paste0(binding$prefix, "_qc_complete"),
            fixture$workflow$config_list, "QC complete")
    })
    fixture
}

#' A lipid or metab project at QC complete on F172 (seed 172001; `values` replaces it), with the omic's GUI configuration
#' (its QC figures drawn by nothing) and the tab's log.
norm2Fixture <- function(root, class, values = kit172Values(172001L)$values) {
    fixture <- norm2PreNorm(root, values, class)
    fixture$class <- class
    fixture$omic <- norm2Omic(class)
    fixture$binding <- kit172Binding(class)
    fixture$prefix <- fixture$binding$prefix
    config <- omicGuiConfig(fixture$omic)
    config$binding$binding$qc_plots <- function(...) invisible(NULL)
    fixture$config <- config
    log <- new.env(parent = emptyenv())
    log$lines <- character()
    fixture$log <- log
    fixture$addLog <- function(entry) log$lines <- c(log$lines, entry)
    fixture
}

norm2Close <- function(fixture) try(closeDIAStateAdapter(fixture$workflow$state_manager), silent = TRUE)
norm2Defer <- function(fixture, envir = parent.frame()) {
    force(fixture)
    withr::defer(norm2Close(fixture), envir = envir)
}
norm2Owner <- function(fixture) fixture$workflow$state_manager
norm2History <- function(fixture) as.character(unlist(norm2Owner(fixture)$getHistory()))
norm2Head <- function(fixture) norm2Owner(fixture)$current_state
norm2Ref <- function(fixture, state = NULL) getWorkflowStateReference(norm2Owner(fixture), state)


norm2Done <- list(design_matrix = "complete", quality_control = "complete", normalization = "complete",
    differential_analysis = "complete", enrichment_analysis = "complete", session_summary = "complete")
norm2Back <- function(normalization = "complete") list(design_matrix = "complete", quality_control = "complete",
    normalization = normalization, differential_analysis = "pending", enrichment_analysis = "disabled",
    session_summary = "disabled")

norm2Inputs <- function(method = "quantile", threshold = 0.5) {
    list(apply_itsd = FALSE, itsd_aggregation = "median", log_offset = 0, norm_method = method, ruv_mode = "skip",
        auto_percentage_min = 1, auto_percentage_max = 20, ruv_grouping_variable = "group",
        separation_metric = "max_difference", k_penalty_weight = 0.5, adaptive_k_penalty = TRUE, ruv_k = 1L,
        ruv_percentage = 20, min_pearson_correlation_threshold = threshold)
}

#' The tab under its app namespace, with the omic's runner installed as the workflow page installs it.
norm2Server <- function(fx, probe) {
    force(fx); force(probe)
    function(input, output, session) {
        runner <- installWorkflowOmicsActions(session, fx$workflow, fx$omic, "norm2", fx$paths)
        if (!is.null(runner)) {
            runner$progress <- function(message) list(set = function(...) invisible(NULL),
                inc = function(...) invisible(NULL), close = function(...) invisible(NULL))
        }
        probe$runner <- runner
        mod_omic_norm_server("norm", fx$workflow, fx$paths, fx$omic, "norm2",
            config = omicGuiConfig(fx$omic)$norm)
    }
}

norm2Table <- function(fx) {
    object <- fx$workflow$state_manager$getState(fx$workflow$state_manager$current_state)
    lapply(methods::slot(object, fx$binding$data_slot), as.data.frame)
}

# One analysis through the tab: each row is what a press leaves of the finished later steps.
norm2Journey <- function(root, managed) {
    fx <- norm2Fixture(root, "lipid")
    norm2Defer(fx, envir = parent.frame())
    probe <- new.env()
    probe$rows <- list()
    if (managed) {
        probe$hold <- FALSE
        omicsManagedChainMocks(fx, probe)
        testthat::local_mocked_bindings(pollWorkflowAction = function(owner) list(status = "complete"),
            .package = "MultiScholaR")
    }
    fx$workflow$tab_status <- norm2Done[c("design_matrix", "quality_control")]
    fx$workflow$tab_status$normalization <- "pending"
    suppressWarnings(suppressMessages(utils::capture.output(shiny::testServer(norm2Server(fx, probe), {
        session$userData$probe_owner <- fx$owner
        presses <- new.env(parent = emptyenv())
        press <- function(button, ..., done = TRUE) {
            if (done) {
                # The differential analysis the marks speak of, of the table now in use.
                kit172Quiet(runWorkflowOmicsReferenceDaAnalysis(fx$binding, fx$owner, getWorkflowStateReference(fx$owner),
                    list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0), kit172Contrasts()))
                fx$workflow$tab_status <- norm2Done
            }
            fx$workflow$analysis_undone <- NULL
            presses[[button]] <- (presses[[button]] %||% 0L) + 1L
            inputs <- norm2Inputs(...)
            do.call(session$setInputs, stats::setNames(inputs, paste0("norm-", names(inputs))))
            do.call(session$setInputs, stats::setNames(list(presses[[button]]), paste0("norm-", button)))
            session$flushReact()
            for (i in seq_len(40L)) session$elapse(100)
            cat("NORM2ROW", managed, button, paste(inputs$norm_method, inputs$min_pearson_correlation_threshold), "head", norm2Head(fx), "da",
                workflowDaResultStatus(fx$workflow$state_manager), "marks", paste(unlist(fx$workflow$tab_status), collapse = ","),
                "table", digest::digest(norm2Table(fx)), "\n", file = stderr())
            list(status = fx$workflow$tab_status, steps = fx$workflow$analysis_undone$steps, table = norm2Table(fx))
        }
        probe$rows$first_run <- press("run_normalization", done = FALSE)
        probe$rows$first_filter <- press("apply_correlation_filter", threshold = 0.9, done = FALSE)
        probe$rows$same_filter <- press("apply_correlation_filter", threshold = 0.9)
        probe$rows$stricter_filter <- press("apply_correlation_filter", threshold = 0.95)
        probe$rows$no_sample_left <- press("apply_correlation_filter", threshold = 1)
        probe$rows$skip <- press("skip_correlation_filter")
        probe$rows$other_method <- press("run_normalization", method = "cyclicloess")
        # A second run that fails (a method that does not exist), then, with the worker, one that is cancelled.
        probe$rows$failed_run <- press("run_normalization", method = "no-such-method")
        if (managed) {
            testthat::local_mocked_bindings(pollWorkflowAction = function(owner) list(status = "cancelled"),
                .package = "MultiScholaR")
            probe$rows$cancelled_run <- press("run_normalization", method = "quantile")
        }
    }))))
    list(fx = fx, rows = probe$rows)
}

norm2Expect <- function(rows) {
    later <- c("differential_analysis", "enrichment_analysis", "session_summary")
    samples <- function(row) ncol(rows[[row]]$table[[1L]])
    expect_null(rows$first_run$steps)
    expect_null(rows$first_filter$steps)
    expect_identical(samples("stricter_filter"), samples("first_filter") - 1L)
    expect_identical(rows$no_sample_left$status[names(norm2Done)], norm2Done)
    expect_null(rows$no_sample_left$steps)
    # The same filter again gives the identical table, but the app holds the differential analysis out of date against the
    # newly saved state, so the later steps follow it.
    expect_identical(rows$same_filter$table, rows$first_filter$table)
    expect_identical(rows$same_filter$steps, later)
    expect_identical(rows$no_sample_left$table, rows$stricter_filter$table)
    for (row in c("same_filter", "stricter_filter", "skip", "other_method")) {
        expect_identical(rows[[row]]$status[later], norm2Back()[later], info = row)
        expect_identical(rows[[row]]$steps, later, info = row)
    }
    expect_identical(rows$stricter_filter$status$normalization, "complete")
    expect_identical(rows$skip$status$normalization, "complete")
    for (row in intersect(c("failed_run", "cancelled_run"), names(rows))) {
        expect_identical(rows[[row]]$status[later], norm2Done[later], info = row)
        expect_null(rows[[row]]$steps, info = row)
    }
}

test_that("in process, a filter or a run that replaces the table sets the later steps back; an identical or refused one does not", {
    skip_if_not(workflowOwnerCapable())
    root <- withr::local_tempdir()
    journey <- norm2Journey(file.path(root, "in"), managed = FALSE)
    norm2Expect(journey$rows)
    # The redone table equals that of an analysis done once with the same settings.
    once <- norm2Fixture(file.path(root, "once"), "lipid")
    norm2Defer(once)
    probe <- new.env()
    once$workflow$tab_status <- norm2Done[c("design_matrix", "quality_control")]
    suppressWarnings(suppressMessages(utils::capture.output(shiny::testServer(norm2Server(once, probe), {
        inputs <- norm2Inputs("cyclicloess")
        do.call(session$setInputs, stats::setNames(inputs, paste0("norm-", names(inputs))))
        session$setInputs(`norm-run_normalization` = 1L)
        session$flushReact()
    }))))
    expect_equal(journey$rows$other_method$table, norm2Table(once), tolerance = 1e-10)
})

test_that("with the worker, the later steps are set back once the run has answered", {
    skip_if_not(workflowOwnerCapable())
    norm2Expect(norm2Journey(withr::local_tempdir(), managed = TRUE)$rows)
})

# Proteomics' correlation step marks Differential abundance as to do although it saves nothing new.
test_that("a proteomics filter that gives the identical table leaves the finished step marks", {
    # The fixture saves no differential analysis; the app's answer for an identical table is that it is still current.
    testthat::local_mocked_bindings(workflowDaResultStatus = function(manager) "current", .package = "MultiScholaR")
    fx <- protNormCoreOwner()
    workflow <- fx$workflow
    source <- getWorkflowStateReference(workflow$state_manager, "protein_replicate_filtered")
    press <- function() suppressMessages(withWorkflowStateScope(workflow$state_manager, function()
        completeProtNormCorrelationWorkflow(finalS4ForDe = source, workflowData = workflow,
            output = new.env(), normData = new.env(), skipped = TRUE, successNotification = "done", completionMessage = "done",
            messagePrefix = "Correlation", showNotificationFn = function(...) NULL, renderTextFn = function(x) x,
            messageFn = function(...) NULL)))
    shiny::isolate({
        press()
        done <- list(quality_control = "complete", normalization = "complete", differential_expression = "complete",
            enrichment_analysis = "complete", session_summary = "complete")
        workflow$tab_status <- done
        press()
        expect_identical(workflow$tab_status[names(done)], done)
        expect_null(workflow$analysis_undone)
    })
})

test_that("a finished Summary made without a differential analysis is set back by a second normalisation", {
    skip_if_not(workflowOwnerCapable())
    fx <- norm2Fixture(withr::local_tempdir(), "lipid")
    norm2Defer(fx)
    probe <- new.env()
    fx$workflow$tab_status <- norm2Done[c("design_matrix", "quality_control")]
    suppressWarnings(suppressMessages(utils::capture.output(shiny::testServer(norm2Server(fx, probe), {
        inputs <- norm2Inputs("quantile")
        do.call(session$setInputs, stats::setNames(inputs, paste0("norm-", names(inputs))))
        session$setInputs(`norm-run_normalization` = 1L)
        session$flushReact()
        fx$workflow$tab_status <- utils::modifyList(norm2Done, list(differential_analysis = "pending"))
        session$setInputs(`norm-norm_method` = "cyclicloess", `norm-run_normalization` = 2L)
        session$flushReact()
        probe$status <- fx$workflow$tab_status
    }))))
    expect_identical(probe$status$session_summary, "disabled")
    expect_identical(probe$status$differential_analysis, "pending")
})
