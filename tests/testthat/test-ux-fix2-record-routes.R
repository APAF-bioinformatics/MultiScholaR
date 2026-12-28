# Every way the Reset's source can stop being findable: after a Reset, quality-control steps are pressed again, so their
# names hold new tables. The record of the next run then names only steps that belong to the analysed table's line.
library(testthat)

routesEnv <- new.env(parent = globalenv())
for (file in c("helper-ux-fix2-record-line.R", "test-ux-fix2-record-line-prot-trx.R",
    "test-ux-fix2-record-undo.R")) {
    for (expression in parse(testthat::test_path(file))) {
        if (is.call(expression) && identical(expression[[1L]], as.name("<-"))) eval(expression, routesEnv)
    }
}
list2env(mget(c("lineQuiet", "lineBorrow", "lineSettings", "lineQc", "lineProject", "lineStandards", "lineRun",
    "lineReset", "lineNoHashes", "lineStrip", "lineUndo"), envir = routesEnv), environment())

routeQc <- function(project, steps) {
    owner <- project$owner
    config <- project$workflow$config_list
    name <- if (identical(project$omic, "lipidomics")) "Lipid" else "Metab"
    lineQuiet(for (step in steps) switch(step,
        intensity = get(sprintf("run%sReferenceIntensityFilter", name))(owner, 1, 0.5, config, hydrate = FALSE),
        duplicates = get(sprintf("run%sReferenceDuplicateResolution", name))(owner, config, hydrate = FALSE),
        finalize = commitWorkflowOmicsStoreStep(owner, paste0(project$prefix, "_qc_finalize"),
            paste0(project$prefix, "_qc_complete"), config, "QC processing complete - ready for normalization")))
}

routeOperations <- function(owner) vapply(buildWorkflowAnalysisRecord(owner)$steps, function(step) step$operation, "")

# What each route does between the first run (RUV and filter) and the second (no RUV, Skip).
routes <- list(
    "Intensity Filter" = function(project) routeQc(project, "intensity"),
    "Resolve Duplicates" = function(project) routeQc(project, "duplicates"),
    "Finalize QC" = function(project) routeQc(project, "finalize"),
    "Intensity Filter and Resolve Duplicates" = function(project) routeQc(project, c("intensity", "duplicates")),
    "Intensity Filter and Finalize QC" = function(project) routeQc(project, c("intensity", "finalize")),
    "Resolve Duplicates and Finalize QC" = function(project) routeQc(project, c("duplicates", "finalize")),
    "all three" = function(project) routeQc(project, c("intensity", "duplicates", "finalize")),
    "Resolve Duplicates and Finalize QC twice" = function(project) routeQc(project, rep(c("duplicates", "finalize"), 2L)),
    "Resolve Duplicates, Finalize QC, Resolve Duplicates" = function(project)
        routeQc(project, c("duplicates", "finalize", "duplicates")),
    "Finalize QC, Resolve Duplicates, Finalize QC" = function(project)
        routeQc(project, c("finalize", "duplicates", "finalize")),
    "all three twice" = function(project) routeQc(project, rep(c("intensity", "duplicates", "finalize"), 2L)),
    "two Resets" = function(project) {
        lineRun(project, lineSettings(ruv = FALSE))
        lineReset(project)
        routeQc(project, c("duplicates", "finalize"))
    },
    "a quality-control step, Undo, then pressed again" = function(project) {
        routeQc(project, "duplicates")
        lineUndo(project$owner, project$omic)
        routeQc(project, c("duplicates", "finalize"))
    })

for (omic in c("lipidomics", "metabolomics")) {
    for (route in names(routes)) {
        test_that(sprintf("%s: after a Reset, %s: no step of the undone run is recorded", omic, route), {
            skip_if_not(workflowOwnerCapable())
            project <- lineProject(omic)
            lineRun(project, lineSettings())
            lineReset(project)
            routes[[route]](project)
            lineRun(project, lineSettings(ruv = FALSE, correlation = FALSE))
            operations <- routeOperations(project$owner)
            expect_false(any(grepl("ruv|pearson|correlation|reset", operations)), info = paste(operations, collapse = " "))
            expect_length(buildWorkflowAnalysisRecord(project$owner)$ruv_diagnostics, 0L)
            # The analysed table's own normalisation and the import are still named.
            states <- vapply(buildWorkflowAnalysisRecord(project$owner)$steps, function(step) step$state, "")
            expect_true(all(paste0(project$prefix, c("_raw_data_s4", "_log2", "_normalized")) %in% states),
                info = paste(states, collapse = " "))
        })
    }

    # A project whose records do not name what each table was made from: only what follows the Reset can be shown.
    test_that(sprintf("%s: an older record without those names lists no undone step", omic), {
        skip_if_not(workflowOwnerCapable())
        project <- lineProject(omic)
        lineRun(project, lineSettings())
        lineReset(project)
        routeQc(project, c("duplicates", "finalize"))
        lineRun(project, lineSettings(ruv = FALSE, correlation = FALSE))
        read <- workflowLineRecord
        testthat::local_mocked_bindings(workflowLineRecord = function(manager, state) {
            record <- read(manager, state)
            record$data$dependencies <- if (!is.null(record)) list()
            record
        })
        operations <- routeOperations(project$owner)
        expect_false(any(grepl("ruv|pearson|correlation|reset", operations)), info = paste(operations, collapse = " "))
    })

    test_that(sprintf("%s: the route in a saved and loaded session records the same steps", omic), {
        skip_if_not(workflowOwnerCapable())
        sessions <- lineBorrow(c("test-workflow-omics-sessions.R", "test-ux-fix2-omics-session.R"))
        case <- sessions$omicsSessionCase(omic)
        project <- lineProject(omic)
        lineRun(project, lineSettings())
        lineReset(project)
        routeQc(project, c("duplicates", "finalize"))
        lineRun(project, lineSettings(ruv = FALSE))
        project$workflow$design_matrix <- project$object@design_matrix
        project$workflow$qc_params <- list(min_pearson_correlation_threshold = 0.5)
        project$workflow[[case$counts_field]] <- list(n = 1L)
        lineQuiet(sessions$omicsSessionExport(case, project$workflow, project$source_dir))
        files <- list.files(project$source_dir, full.names = TRUE)
        files <- files[!dir.exists(files)]
        loaded <- lineQuiet(sessions$omicsParityLoad(case, files, withr::local_tempdir()))
        expect_identical(unname(routeOperations(loaded$workflow$state_manager)), unname(routeOperations(project$owner)))
    })
}

# Pressed again after a Reset and then both undone, neither name holds the table the Reset brought back; the list kept
# with that table still names its steps.
for (omic in c("lipidomics", "metabolomics")) {
    test_that(sprintf("%s: Resolve Duplicates and Finalize QC pressed after a Reset and undone: the table's own are listed",
        omic), {
        skip_if_not(workflowOwnerCapable())
        project <- lineProject(omic)
        lineRun(project, lineSettings())
        lineReset(project)
        routeQc(project, c("duplicates", "finalize"))
        lineUndo(project$owner, omic)
        lineUndo(project$owner, omic)
        lineRun(project, lineSettings(ruv = FALSE, correlation = FALSE))
        states <- vapply(buildWorkflowAnalysisRecord(project$owner)$steps, function(step) step$state, "")
        expect_false(any(grepl("ruv|correlation|reset", states)), info = paste(states, collapse = " "))
        expect_identical(sum(states == paste0(project$prefix, "_duplicates_resolved")), 1L,
            info = paste(states, collapse = " "))
        expect_identical(sum(states == paste0(project$prefix, "_qc_complete")), 1L, info = paste(states, collapse = " "))
        source_dir <- withr::local_tempdir()
        writeWorkflowAnalysisRecord(project$owner, file.path(source_dir, "analysis_record.json"))
        facts <- reportStepFacts(source_dir)
        expect_null(facts$note)
        text <- reportOmicsDuplicateText(facts, project$prefix, "lipid")
        expect_no_match(text, "is not recorded", fixed = TRUE)
        expect_no_match(text, "was not applied", fixed = TRUE)
    })
}

for (again in list("filter" = 1L, "Finalize QC" = 2L, "filter and Finalize QC" = 1:2, "both twice" = c(1:2, 1:2),
    "filter, Finalize QC, filter" = c(1L, 2L, 1L))) {
    test_that(sprintf("transcriptomics: after a Reset, step %s pressed again: no undone step is recorded",
        paste(again, collapse = " and ")), {
        skip_if_not_installed("edgeR")
        corpus <- module_ci_trx_corpus()
        borrowed <- routesEnv$borrowed
        project <- module_ci_trx_project(corpus)
        data <- omicNormReactiveState()
        borrowed$k264Run(project, data, borrowed$k264Legacy2, borrowed$k264Start())
        kit172Quiet(shiny::isolate(resetTrxNormalisation(project$owner, data, project$workflow$config_list,
            function(...) NULL, function(...) NULL, function(...) NULL)))
        lineQuiet({
            for (step in again) if (step == 1L) runTrxReferenceExpressionFilter(project$owner, list()) else
                commitWorkflowOmicsStoreStep(project$owner, "trx_qc_finalize", "trx_qc_complete", list(),
                    "QC processing complete - ready for normalization")
        })
        borrowed$k264Run(project, data, borrowed$k264Design, borrowed$k264Start())
        operations <- routeOperations(project$owner)
        expect_false(any(grepl("reset", operations)), info = paste(operations, collapse = " "))
        expect_identical(sum(operations == "trx_ruvs"), 1L)
    })
}
