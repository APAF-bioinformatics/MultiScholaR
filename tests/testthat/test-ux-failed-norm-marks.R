# A normalisation that fails or is cancelled after the run rule moved the table sets the finished later steps back, with
# one notice that says where the table is; where the table is the one of the press, everything stays.

library(testthat)

normFailBinding <- c(lipid = "lipidomics", metab = "metabolomics")

normFailFixture <- function(root, class) {
    values <- kit172Values(172001L)$values
    fixture <- kit172Owner(root, kit172Object(values, class), class)
    binding <- kit172Binding(class)
    kit172Quiet({
        runWorkflowOmicsReferenceIntensityFilter(binding, fixture$owner, 1, 0.5, fixture$workflow$config_list)
        commitWorkflowOmicsStoreStep(fixture$owner, paste0(binding$prefix, "_qc_finalize"), paste0(binding$prefix, "_qc_complete"),
            fixture$workflow$config_list, "QC complete")
    })
    fixture$omic <- normFailBinding[[class]]
    fixture
}

normFailInputs <- function(...) utils::modifyList(list(apply_itsd = FALSE, itsd_aggregation = "median", log_offset = 0,
    norm_method = "quantile", ruv_mode = "skip", auto_percentage_min = 1, auto_percentage_max = 20,
    ruv_grouping_variable = "group", separation_metric = "max_difference", k_penalty_weight = 0.5, adaptive_k_penalty = TRUE,
    ruv_k = 1L, ruv_percentage = 20, min_pearson_correlation_threshold = 0.5), list(...))

normFailServer <- function(fx) {
    force(fx)
    function(input, output, session) {
        runner <- installWorkflowOmicsActions(session, fx$workflow, fx$omic, "normfail", fx$paths)
        if (!is.null(runner)) {
            runner$progress <- function(message) list(set = function(...) invisible(NULL),
                inc = function(...) invisible(NULL), close = function(...) invisible(NULL))
        }
        mod_omic_norm_server("norm", fx$workflow, fx$paths, fx$omic, "normfail", config = omicGuiConfig(fx$omic)$norm)
    }
}

# One good run; then, with the later steps finished, a run that fails and, with the worker, one that is cancelled.
normFailJourney <- function(fx, managed, good, bad, root) {
    log <- new.env(parent = emptyenv())
    log$notes <- character()
    protNormW3Notices(log, root)
    if (managed) {
        probe <- new.env()
        probe$hold <- FALSE
        omicsManagedChainMocks(fx, probe)
        testthat::local_mocked_bindings(pollWorkflowAction = function(owner) list(status = "complete"),
            .package = "MultiScholaR")
    }
    trx <- identical(fx$omic, "transcriptomics")
    done <- if (trx) list(design_matrix = "complete", quality_control = "complete", normalization = "complete",
        differential_expression = "complete", session_summary = "complete") else list(design_matrix = "complete",
        quality_control = "complete", normalization = "complete", differential_analysis = "complete", session_summary = "complete")
    da <- if (trx) "differential_expression" else "differential_analysis"
    fx$workflow$tab_status <- utils::modifyList(done, list(normalization = "pending", session_summary = "disabled"))
    rows <- new.env(parent = emptyenv())
    suppressWarnings(suppressMessages(utils::capture.output(shiny::testServer(normFailServer(fx), {
        session$userData$probe_owner <- fx$owner
        presses <- 0L
        press <- function(inputs) {
            log$notes <- character()
            presses <<- presses + 1L
            do.call(session$setInputs, stats::setNames(inputs, paste0("norm-", names(inputs))))
            session$setInputs(`norm-run_normalization` = presses)
            session$flushReact()
            for (i in seq_len(40L)) session$elapse(100)
            list(status = fx$workflow$tab_status, head = fx$owner$current_state,
                notes = grep("did not finish|no longer match", log$notes, value = TRUE))
        }
        rows$first <- press(good)
        fx$workflow$tab_status <- done
        rows$failed <- press(bad)
        if (managed) {
            rows$second <- press(good)
            fx$workflow$tab_status <- done
            testthat::local_mocked_bindings(pollWorkflowAction = function(owner) list(status = "cancelled"),
                .package = "MultiScholaR")
            rows$cancelled <- press(good)
        }
    }))))
    list(rows = as.list(rows), done = done, da = da)
}

normFailExpect <- function(result, place) {
    for (row in intersect(c("failed", "cancelled"), names(result$rows))) {
        got <- result$rows[[row]]
        expect_identical(got$status$normalization, "pending", info = row)
        expect_identical(got$status[[result$da]], "pending", info = row)
        expect_identical(got$status$session_summary, "disabled", info = row)
        expect_identical(got$status$quality_control, "complete", info = row)
        expect_length(got$notes, 1L)
        expect_match(got$notes, "The normalisation did not finish. Your table is back at ", fixed = TRUE, info = row)
    }
    expect_match(result$rows$failed$notes, place, fixed = TRUE)
}

for (class in c("lipid", "metab")) for (managed in c(FALSE, TRUE)) local({
    class <- class
    managed <- managed
    test_that(paste(class, if (managed) "with the worker" else "in process", "- a failed or cancelled run sets the later steps back"), {
        skip_if_not(workflowOwnerCapable())
        root <- withr::local_tempdir()
        fx <- normFailFixture(root, class)
        withr::defer(try(closeDIAStateAdapter(fx$workflow$state_manager), silent = TRUE))
        result <- normFailJourney(fx, managed, normFailInputs(), normFailInputs(norm_method = "no-such-method"), root)
        normFailExpect(result, "the log2 step; run Normalisation, Differential abundance, Summary again.")
    })
})

for (managed in c(FALSE, TRUE)) local({
    managed <- managed
    test_that(paste("RNA", if (managed) "with the worker" else "in process", "- a failed or cancelled run sets the later steps back"), {
        skip_if_not(workflowOwnerCapable())
        skip_if_not_installed("edgeR")
        project <- module_ci_trx_project(module_ci_trx_corpus())
        project$omic <- "transcriptomics"
        good <- list(ruv_mode = "manual", ruv_k = 2L, ruv_percentage = 10)
        result <- normFailJourney(project, managed, good, utils::modifyList(good, list(ruv_k = 500L)), dirname(project$paths$publication_graphs_dir))
        normFailExpect(result, "run Normalisation, Differential expression, Summary again.")
    })
})

test_that("a run that fails before anything moved leaves every mark", {
    skip_if_not(workflowOwnerCapable())
    fx <- normFailFixture(withr::local_tempdir(), "lipid")
    withr::defer(try(closeDIAStateAdapter(fx$workflow$state_manager), silent = TRUE))
    done <- list(quality_control = "complete", normalization = "complete", differential_analysis = "complete",
        session_summary = "complete")
    fx$workflow$tab_status <- done
    shiny::isolate(settleNormFailedSteps(fx$workflow, normRunStartState(fx$workflow)))
    expect_identical(shiny::isolate(fx$workflow$tab_status), done)
})

# Proteomics saves the normalised table only when the run succeeds: a failed second run leaves it as it was.
for (managed in c(FALSE, TRUE)) local({
    managed <- managed
    test_that(paste("proteomics", if (managed) "with the worker" else "in process", "- a failed second run leaves table and marks"), {
        skip_if_not(workflowOwnerCapable())
        fixture <- protNormCoreOwner()
        log <- new.env(parent = emptyenv())
        log$notes <- character()
        protNormW3Notices(log, fixture$root)
        probe <- new.env()
        if (managed) protNormW3Managed(fixture, probe)
        done <- list(quality_control = "complete", normalization = "complete", differential_expression = "complete",
            enrichment_analysis = "complete", session_summary = "complete")
        seen <- new.env(parent = emptyenv())
        protNormCoreQuiet(utils::capture.output(shiny::testServer(mod_prot_norm_server, args = list(
            workflow_data = fixture$workflow, experiment_paths = fixture$paths, omic_type = "proteomics",
            experiment_label = "core"), {
            click <- protNormW3Clicker()
            # With the worker a run is several operations; each press is followed until the last has answered.
            answered <- function() {
                session$flushReact()
                if (managed) for (i in seq_len(40L)) session$elapse(100)
            }
            do.call(click, c(list("run_normalization"), protNormW3Inputs("skip")))(session)
            answered()
            fixture$workflow$tab_status <- done
            seen$history <- unlist(fixture$manager$getHistory())
            seen$table <- getWorkflowStateReference(fixture$manager)$entity_id
            seen$notes <- length(log$notes)
            # An unknown method means "none" for proteins, so the second run is made to fail in the normaliser itself; the
            # mock ends with the press, so that it cannot reach another test.
            testthat::with_mocked_bindings({
                click("run_normalization", norm_method = "cyclicloess")(session)
                answered()
            }, resolveProtLimmaNormalizer = function(name) function(...) stop("normfail boom"), .package = "MultiScholaR")
        })))
        cat("NORMFAIL proteomics", managed, "history", paste(unlist(fixture$manager$getHistory()), collapse = ">"),
            "same table", identical(getWorkflowStateReference(fixture$manager)$entity_id, seen$table), "marks",
            paste(unlist(shiny::isolate(fixture$workflow$tab_status)), collapse = ","), "notes",
            paste(utils::tail(log$notes, length(log$notes) - seen$notes), collapse = " | "), "\n", file = stderr())
        expect_true("normalized" %in% seen$history)
        expect_true(any(grepl("normfail boom", log$notes, fixed = TRUE)))
        expect_identical(unlist(fixture$manager$getHistory()), seen$history)
        expect_identical(getWorkflowStateReference(fixture$manager)$entity_id, seen$table)
        expect_identical(shiny::isolate(fixture$workflow$tab_status)[names(done)], done)
    })
})

# "Reset to Pre-Normalization" moves the table as a rerun does: the finished later steps follow it at Reset's own end.
# `how`: a finished analysis, nothing analysed, a Reset that fails in its save, a refused press.
resetMarksJourney <- function(fx, root, hows = c("analysed", "nothing", "failed", "refused"), good = normFailInputs()) {
    log <- new.env(parent = emptyenv())
    log$notes <- character()
    protNormW3Notices(log, root)
    trx <- identical(fx$omic, "transcriptomics")
    da <- if (trx) "differential_expression" else "differential_analysis"
    done <- stats::setNames(as.list(rep("complete", 5L)),
        c("design_matrix", "quality_control", "normalization", da, "session_summary"))
    before <- utils::modifyList(done, stats::setNames(list("pending", "disabled"), c(da, "session_summary")))
    rows <- new.env(parent = emptyenv())
    fx$workflow$tab_status <- utils::modifyList(before, list(normalization = "pending"))
    suppressWarnings(suppressMessages(utils::capture.output(shiny::testServer(normFailServer(fx), {
        session$userData$probe_owner <- fx$owner
        presses <- new.env(parent = emptyenv())
        press <- function(button, inputs = list()) {
            presses[[button]] <- (presses[[button]] %||% 0L) + 1L
            inputs <- c(inputs, stats::setNames(list(presses[[button]]), button))
            do.call(session$setInputs, stats::setNames(inputs, paste0("norm-", names(inputs))))
            session$flushReact()
        }
        for (how in hows) {
            press("run_normalization", good)
            fx$workflow$tab_status <- if (identical(how, "nothing")) before else done
            fx$workflow$analysis_undone <- NULL
            log$notes <- character()
            table <- normTableInUse(fx$owner)
            if (identical(how, "failed")) {
                testthat::with_mocked_bindings(press("reset_normalization"),
                    commitWorkflowOmicsStoreStep = function(...) stop("reset boom"), .package = "MultiScholaR")
            } else if (identical(how, "refused")) {
                testthat::with_mocked_bindings(press("reset_normalization"),
                    workflowPressRefused = function(...) TRUE, .package = "MultiScholaR")
            } else {
                press("reset_normalization")
            }
            rows[[how]] <- list(status = fx$workflow$tab_status, steps = fx$workflow$analysis_undone$steps,
                moved = !identical(normTableInUse(fx$owner), table),
                notes = grep("no longer match", log$notes, value = TRUE))
            if (identical(how, "analysed") && !trx) {
                # What reads the mark, or follows the run, after the Reset: the Differential abundance tab's fallback to
                # the table in use, the next-step line and the session export.
                log$notes <- character()
                press("export_session")
                rows[[how]]$fallback <- omicDaHeadFallbackAllowed(fx$workflow, list(omic_type = fx$omic))
                rows[[how]]$next_step <- output$`norm-norm_next_step`
                rows[[how]]$export <- grep("complete normalization before exporting", log$notes, value = TRUE)
            }
        }
    }))))
    list(rows = as.list(rows), done = done, before = before, da = da)
}

resetMarksExpect <- function(result) {
    got <- result$rows$analysed
    expect_true(got$moved)
    expect_identical(got$status[[result$da]], "pending")
    expect_identical(got$status$session_summary, "disabled")
    expect_identical(got$status$normalization, "pending")
    if (identical(result$da, "differential_analysis")) {
        expect_false(got$fallback)
        expect_null(got$next_step)
        expect_length(got$export, 1L)
    }
    expect_identical(got$status$quality_control, "complete")
    expect_setequal(got$steps, c(result$da, "session_summary"))
    expect_length(got$notes, 1L)
    nothing <- result$rows$nothing
    expect_length(nothing$notes, 0L)
    expect_null(nothing$steps)
    expect_identical(nothing$status$session_summary, "disabled")
    expect_identical(nothing$status$normalization, "pending")
    for (how in intersect(c("failed", "refused"), names(result$rows))) {
        got <- result$rows[[how]]
        expect_false(got$moved, info = how)
        expect_identical(got$status, result$done, info = how)
        expect_null(got$steps, info = how)
        expect_length(got$notes, 0L)
    }
}

for (class in c("lipid", "metab")) local({
    class <- class
    test_that(paste(class, "- Reset after a finished analysis sets the later steps back"), {
        skip_if_not(workflowOwnerCapable())
        root <- withr::local_tempdir()
        fx <- normFailFixture(root, class)
        withr::defer(try(closeDIAStateAdapter(fx$workflow$state_manager), silent = TRUE))
        resetMarksExpect(resetMarksJourney(fx, root))
    })
})

test_that("RNA - Reset after a finished analysis sets the later steps back", {
    skip_if_not(workflowOwnerCapable())
    skip_if_not_installed("edgeR")
    project <- module_ci_trx_project(module_ci_trx_corpus())
    project$omic <- "transcriptomics"
    resetMarksExpect(resetMarksJourney(project, dirname(project$paths$publication_graphs_dir),
        good = list(ruv_mode = "manual", ruv_k = 2L, ruv_percentage = 10)))
})

test_that("proteomics - Reset after a finished analysis sets the later steps back", {
    skip_if_not(workflowOwnerCapable())
    fixture <- protNormCoreOwner()
    log <- new.env(parent = emptyenv())
    log$notes <- character()
    protNormW3Notices(log, fixture$root)
    done <- list(quality_control = "complete", normalization = "complete", differential_expression = "complete",
        enrichment_analysis = "complete", session_summary = "complete")
    before <- utils::modifyList(done, list(differential_expression = "pending", enrichment_analysis = "disabled",
        session_summary = "disabled"))
    rows <- new.env(parent = emptyenv())
    protNormCoreQuiet(utils::capture.output(shiny::testServer(mod_prot_norm_server, args = list(
        workflow_data = fixture$workflow, experiment_paths = fixture$paths, omic_type = "proteomics",
        experiment_label = "core"), {
        click <- protNormW3Clicker()
        for (how in c("analysed", "nothing")) {
            do.call(click, c(list("run_normalization"), protNormW3Inputs("skip")))(session)
            session$flushReact()
            fixture$workflow$tab_status <- if (identical(how, "nothing")) before else done
            fixture$workflow$analysis_undone <- NULL
            log$notes <- character()
            table <- getWorkflowStateReference(fixture$manager)$entity_id
            click("reset_normalization")(session)
            session$flushReact()
            rows[[how]] <- list(status = fixture$workflow$tab_status, steps = fixture$workflow$analysis_undone$steps,
                moved = !identical(getWorkflowStateReference(fixture$manager)$entity_id, table),
                notes = grep("no longer match", log$notes, value = TRUE))
        }
    })))
    got <- rows$analysed
    expect_true(got$moved)
    # Proteomics' own Reset puts Normalisation back to do and Differential abundance off.
    expect_identical(got$status$normalization, "pending")
    expect_identical(got$status$differential_expression, "disabled")
    expect_identical(got$status$enrichment_analysis, "disabled")
    expect_identical(got$status$session_summary, "disabled")
    expect_setequal(got$steps, c("differential_expression", "enrichment_analysis", "session_summary"))
    expect_length(got$notes, 1L)
    expect_length(rows$nothing$notes, 0L)
    expect_null(rows$nothing$steps)
})
