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
            cat("PROBE", managed, "history", paste(unlist(fixture$manager$getHistory()), collapse = ">"), "operations",
                paste(vapply(probe$actions, function(a) a$operation, ""), collapse = ","), "notes",
                paste(log$notes, collapse = " | "), "\n", file = stderr())
            # An unknown method means "none" for proteins, so the second run is made to fail in the normaliser itself.
            testthat::local_mocked_bindings(resolveProtLimmaNormalizer = function(name) function(...) stop("normfail boom"),
                .package = "MultiScholaR")
            click("run_normalization", norm_method = "cyclicloess")(session)
            answered()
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
