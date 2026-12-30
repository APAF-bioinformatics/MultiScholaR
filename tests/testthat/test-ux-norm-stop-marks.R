# A step of the Normalisation page that stops after it has moved the table: the finished later steps are set back and the
# notice says where the table is, by the app's own step names. With the worker the notice lists what was finished at the
# press. A second Reset says that nothing was left to reset.

library(testthat)

# The fixtures of the failed-run file, evaluated here.
for (call in parse(test_path("test-ux-failed-norm-marks.R"))) {
    if (is.call(call) && identical(call[[1L]], as.name("<-")) && startsWith(as.character(call[[2L]])[[1L]], "normFail")) eval(call)
}

stopDone <- list(design_matrix = "complete", quality_control = "complete", normalization = "complete",
    differential_analysis = "complete", session_summary = "complete")

stopNotes <- function(root, env = parent.frame()) {
    log <- new.env(parent = emptyenv())
    log$notes <- character()
    protNormW3Notices(log, root, env)
    log
}

# The tab with the omic's own settings; `fail$on` makes the correlation filter stop after it has started.
stopServer <- function(fx, fail) {
    force(fx); force(fail)
    config <- omicGuiConfig(fx$omic)$norm
    real <- config$correlation
    config$correlation$in_process <- function(...) if (isTRUE(fail$on)) stop("corr boom") else real$in_process(...)
    config$correlation$managed <- function(binding, runner, grouping, threshold, config_list, finish, failed, start) {
        if (!isTRUE(fail$on)) return(real$managed(binding, runner, grouping, threshold, config_list, finish, failed, start))
        start()
        failed(simpleError("corr boom"))
    }
    function(input, output, session) {
        runner <- installWorkflowOmicsActions(session, fx$workflow, fx$omic, "normstop", fx$paths)
        if (!is.null(runner)) {
            runner$progress <- function(message) list(set = function(...) invisible(NULL),
                inc = function(...) invisible(NULL), close = function(...) invisible(NULL))
        }
        mod_omic_norm_server("norm", fx$workflow, fx$paths, fx$omic, "normstop", config = config)
    }
}

# Run `code(press)` in the tab; `press(button, inputs)` returns once the worker, if any, has answered.
stopDrive <- function(fx, managed, code, env = parent.frame()) {
    fail <- new.env(parent = emptyenv())
    probe <- new.env()
    probe$hold <- FALSE
    if (managed) {
        omicsManagedChainMocks(fx, probe)
        testthat::local_mocked_bindings(pollWorkflowAction = function(owner) list(status = if (isTRUE(probe$hold))
            "running" else "complete"), .package = "MultiScholaR")
    }
    suppressWarnings(suppressMessages(utils::capture.output(shiny::testServer(stopServer(fx, fail), {
        session$userData$probe_owner <- fx$owner
        presses <- new.env(parent = emptyenv())
        settle <- function() {
            session$flushReact()
            if (managed) for (i in seq_len(40L)) session$elapse(100)
        }
        press <- function(button, inputs = list()) {
            presses[[button]] <- (presses[[button]] %||% 0L) + 1L
            inputs <- c(inputs, stats::setNames(list(presses[[button]]), button))
            do.call(session$setInputs, stats::setNames(inputs, paste0("norm-", names(inputs))))
            settle()
        }
        code(press, settle, probe, fail)
    }))))
}

for (class in c("lipid", "metab")) for (managed in c(FALSE, TRUE)) local({
    class <- class
    managed <- managed
    test_that(paste(class, if (managed) "with the worker" else "in process",
        "- a correlation filter or Skip that stops sets the later steps back"), {
        skip_if_not(workflowOwnerCapable())
        root <- withr::local_tempdir()
        fx <- normFailFixture(root, class)
        withr::defer(try(closeDIAStateAdapter(fx$workflow$state_manager), silent = TRUE))
        log <- stopNotes(root)
        rows <- new.env()
        fx$workflow$tab_status <- utils::modifyList(stopDone, list(normalization = "pending",
            differential_analysis = "pending", session_summary = "disabled"))
        stopDrive(fx, managed, function(press, settle, probe, fail) {
            press("run_normalization", normFailInputs())
            row <- function(name, button, stops) {
                press("apply_correlation_filter", list(min_pearson_correlation_threshold = 0.5))
                fx$workflow$tab_status <- stopDone
                table <- normTableInUse(fx$owner)
                log$notes <- character()
                stops(function() press(button, list(min_pearson_correlation_threshold = 0.6)))
                rows[[name]] <- list(status = fx$workflow$tab_status, moved = !identical(normTableInUse(fx$owner), table),
                    notes = grep("did not finish|no longer match", log$notes, value = TRUE))
            }
            row("apply", "apply_correlation_filter", function(go) { fail$on <- TRUE; go(); fail$on <- FALSE })
            row("skip", "skip_correlation_filter", function(go) testthat::with_mocked_bindings(go(),
                commitWorkflowOmicsStoreStep = function(...) stop("skip boom"), .package = "MultiScholaR"))
        })
        for (name in c("apply", "skip")) {
            got <- rows[[name]]
            expect_true(got$moved, info = name)
            expect_identical(got$status$differential_analysis, "pending", info = name)
            expect_identical(got$status$session_summary, "disabled", info = name)
            expect_identical(got$status$normalization, "pending", info = name)
            expect_length(got$notes, 1L)
            expect_match(got$notes, paste("The correlation filter did not finish. Your table is at the Normalisation step;",
                "apply or skip the filter, then run Differential abundance, Summary again."), fixed = TRUE, info = name)
        }
    })
})

# The app marks Differential abundance to do as soon as the table moves, so while the worker runs the mark is already
# gone: the notice still lists what was finished at the press.
for (class in c("lipid", "RNA")) local({
    class <- class
    test_that(paste(class, "with the worker - the notice lists the steps finished at the press"), {
        skip_if_not(workflowOwnerCapable())
        if (identical(class, "RNA")) {
            skip_if_not_installed("edgeR")
            fx <- module_ci_trx_project(module_ci_trx_corpus())
            fx$omic <- "transcriptomics"
            root <- dirname(fx$paths$publication_graphs_dir)
            good <- list(ruv_mode = "manual", ruv_k = 2L, ruv_percentage = 10)
            da <- "differential_expression"
            name <- "Differential expression"
        } else {
            root <- withr::local_tempdir()
            fx <- normFailFixture(root, class)
            withr::defer(try(closeDIAStateAdapter(fx$workflow$state_manager), silent = TRUE))
            good <- normFailInputs()
            da <- "differential_analysis"
            name <- "Differential abundance"
        }
        done <- stats::setNames(as.list(rep("complete", 5L)),
            c("design_matrix", "quality_control", "normalization", da, "session_summary"))
        log <- stopNotes(root)
        fx$workflow$tab_status <- utils::modifyList(done, stats::setNames(list("pending", "pending", "disabled"),
            c("normalization", da, "session_summary")))
        rows <- new.env()
        stopDrive(fx, TRUE, function(press, settle, probe, fail) {
            press("run_normalization", good)
            fx$workflow$tab_status <- done
            log$notes <- character()
            probe$hold <- TRUE
            press("run_normalization", utils::modifyList(good, list(ruv_percentage = 30,
                norm_method = if (identical(class, "RNA")) NULL else "cyclicloess")))
            status <- fx$workflow$tab_status
            status[[da]] <- "pending"
            fx$workflow$tab_status <- status
            probe$hold <- FALSE
            for (i in seq_len(40L)) settle()
            rows$notes <- grep("no longer match", log$notes, value = TRUE)
        })
        expect_length(rows$notes, 1L)
        expect_match(rows$notes, paste0("Run ", name, ", Summary again"), fixed = TRUE)
    })
})

# Proteomics saves the new table before its figures are drawn: a worker that stops in the figures leaves it in use.
test_that("proteomics with the worker - a run that stops in the figures sets the later steps back and says so truly", {
    skip_if_not(workflowOwnerCapable())
    fixture <- protNormCoreOwner()
    log <- stopNotes(fixture$root)
    probe <- new.env()
    protNormW3Managed(fixture, probe)
    stops <- new.env()
    stops$on <- FALSE
    testthat::local_mocked_bindings(pollWorkflowAction = function(owner) {
        ran <- vapply(probe$actions, function(action) action$operation, "")
        saved <- length(ran) > stops$from && any(utils::tail(ran, -stops$from) == "normalization-ruv")
        if (isTRUE(stops$on) && saved && identical(utils::tail(ran, 1L), "normalization-qc-figures")) {
            return(list(status = "worker_failed"))
        }
        list(status = "complete")
    }, .package = "MultiScholaR")
    done <- list(quality_control = "complete", normalization = "complete", differential_expression = "complete",
        enrichment_analysis = "complete", session_summary = "complete")
    rows <- new.env()
    protNormCoreQuiet(utils::capture.output(shiny::testServer(mod_prot_norm_server, args = list(
        workflow_data = fixture$workflow, experiment_paths = fixture$paths, omic_type = "proteomics",
        experiment_label = "core"), {
        click <- protNormW3Clicker()
        answered <- function() {
            session$flushReact()
            for (i in seq_len(40L)) session$elapse(100)
        }
        do.call(click, c(list("run_normalization"), protNormW3Inputs("skip")))(session)
        answered()
        fixture$workflow$tab_status <- done
        rows$table <- getWorkflowStateReference(fixture$manager)$entity_id
        log$notes <- character()
        stops$on <- TRUE
        stops$from <- length(probe$actions)
        click("run_normalization", norm_method = "cyclicloess")(session)
        answered()
        rows$status <- fixture$workflow$tab_status
        rows$steps <- fixture$workflow$analysis_undone$steps
        rows$moved <- !identical(getWorkflowStateReference(fixture$manager)$entity_id, rows$table)
        rows$notes <- log$notes
    })))
    cat("NORMSTOP proteomics notes", paste(rows$notes, collapse = " | "), "\n", file = stderr())
    expect_true(rows$moved)
    expect_identical(rows$status$enrichment_analysis, "disabled")
    expect_identical(rows$status$session_summary, "disabled")
    expect_identical(rows$status$normalization, "pending")
    expect_true("session_summary" %in% rows$steps)
    expect_false(any(grepl("result was not saved", rows$notes, fixed = TRUE)))
    expect_true(any(grepl(paste("The normalisation did not finish. Your table is at the Normalisation step; run",
        "Normalisation, Differential abundance, Enrichment, Summary again."), rows$notes, fixed = TRUE)))
})

test_that("proteomics - RUV covariates that stop after the table moved set the later steps back", {
    skip_if_not(workflowOwnerCapable())
    fixture <- protNormCoreOwner()
    log <- stopNotes(fixture$root)
    done <- list(quality_control = "complete", normalization = "complete", differential_expression = "complete",
        enrichment_analysis = "complete", session_summary = "complete")
    rows <- new.env()
    protNormCoreQuiet(utils::capture.output(shiny::testServer(mod_prot_norm_server, args = list(
        workflow_data = fixture$workflow, experiment_paths = fixture$paths, omic_type = "proteomics",
        experiment_label = "core"), {
        click <- protNormW3Clicker()
        do.call(click, c(list("run_normalization"), protNormW3Inputs("skip")))(session)
        session$flushReact()
        fixture$workflow$tab_status <- done
        # A runner that stops once the table has moved, as the worker does after it has saved the step's table.
        runner <- list(run = function(actions, done = NULL, failed = NULL, ...) {
            withDIAStateScope(fixture$manager, function() selectDIAStateReference(fixture$manager,
                "protein_replicate_filtered"))
            failed(simpleError("ruv boom"))
        })
        dispatchProtNormRuvCovariates(runner, list(ruv_mode = "covariates"), fixture$workflow, new.env(),
            fixture$paths, NULL, function() "group", function(...) NULL, function(e) NULL)
        rows$status <- shiny::isolate(fixture$workflow$tab_status)
    })))
    expect_identical(rows$status$enrichment_analysis, "disabled")
    expect_identical(rows$status$session_summary, "disabled")
    expect_identical(rows$status$normalization, "pending")
})

test_that("internal standards that were ticked but not applied are not named as the table's step", {
    skip_if_not(workflowOwnerCapable())
    root <- withr::local_tempdir()
    fx <- normFailFixture(root, "lipid")
    withr::defer(try(closeDIAStateAdapter(fx$workflow$state_manager), silent = TRUE))
    log <- stopNotes(root)
    rows <- new.env()
    fx$workflow$tab_status <- utils::modifyList(stopDone, list(normalization = "pending",
        differential_analysis = "pending", session_summary = "disabled"))
    stopDrive(fx, FALSE, function(press, settle, probe, fail) {
        press("run_normalization", normFailInputs(apply_itsd = TRUE))
        fx$workflow$tab_status <- stopDone
        log$notes <- character()
        testthat::with_mocked_bindings(press("run_normalization", normFailInputs(apply_itsd = TRUE, log_offset = 1)),
            runWorkflowOmicsReferenceLog2 = function(...) stop("log boom"), .package = "MultiScholaR")
        rows$head <- fx$owner$current_state
        rows$notes <- grep("did not finish", log$notes, value = TRUE)
    })
    expect_identical(rows$head, "lipid_itsd_norm")
    expect_length(rows$notes, 1L)
    expect_match(rows$notes, "Your table is at the Finalise QC step;", fixed = TRUE)
})

for (class in c("lipid", "RNA")) local({
    class <- class
    test_that(paste(class, "- a second Reset says the table is already at the pre-normalisation step"), {
        skip_if_not(workflowOwnerCapable())
        if (identical(class, "RNA")) {
            skip_if_not_installed("edgeR")
            fx <- module_ci_trx_project(module_ci_trx_corpus())
            fx$omic <- "transcriptomics"
            root <- dirname(fx$paths$publication_graphs_dir)
            good <- list(ruv_mode = "manual", ruv_k = 2L, ruv_percentage = 10)
        } else {
            root <- withr::local_tempdir()
            fx <- normFailFixture(root, class)
            withr::defer(try(closeDIAStateAdapter(fx$workflow$state_manager), silent = TRUE))
            good <- normFailInputs()
        }
        log <- stopNotes(root)
        fx$workflow$tab_status <- list(design_matrix = "complete", quality_control = "complete", normalization = "pending")
        rows <- new.env()
        stopDrive(fx, FALSE, function(press, settle, probe, fail) {
            press("run_normalization", good)
            press("reset_normalization")
            status <- fx$workflow$tab_status
            history <- diaStateHistory(fx$owner)
            table <- normTableInUse(fx$owner)
            log$notes <- character()
            press("reset_normalization")
            rows$same <- identical(normTableInUse(fx$owner), table) && identical(diaStateHistory(fx$owner), history) &&
                identical(fx$workflow$tab_status, status)
            rows$notes <- log$notes
        })
        expect_true(rows$same)
        expect_length(rows$notes, 1L)
        expect_match(rows$notes, "The table is already at the pre-normalisation step, so nothing was changed.", fixed = TRUE)
    })
})

test_that("a Reset has nothing to do at an earlier Reset, or at Quality Control's end with a start no state holds", {
    skip_if_not(workflowOwnerCapable())
    fx <- normFailFixture(withr::local_tempdir(), "lipid")
    withr::defer(try(closeDIAStateAdapter(fx$workflow$state_manager), silent = TRUE))
    held <- getWorkflowStateReference(fx$owner)
    gone <- held
    gone$entity_id <- strrep("0", 64L)
    expect_false(omicNormResetHasNothing(fx$owner, held))
    expect_false(omicNormResetHasNothing(fx$owner, NULL))
    expect_true(omicNormResetHasNothing(fx$owner, gone))
})
