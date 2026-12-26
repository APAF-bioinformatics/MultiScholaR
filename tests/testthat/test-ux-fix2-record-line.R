# The record, its report and the integration input describe the steps that led to the table that was analysed. A Reset of
# lipidomics, metabolomics or transcriptomics keeps the steps it undid in the history; each case runs one set of settings,
# Reset (or runs again directly), the second set, and compares with a new project that ran the second set only.
library(testthat)

lineQuiet <- function(expr) {
    value <- NULL
    utils::capture.output(value <- suppressWarnings(suppressMessages(expr)))
    value
}

lineSettings <- function(ruv = TRUE, k = 1L, itsd = TRUE, correlation = TRUE) {
    list(ruv = ruv, k = k, itsd = itsd, correlation = correlation)
}

# A project after quality control.
lineProject <- function(omic, env = parent.frame()) {
    lipid <- identical(omic, "lipidomics")
    fixture <- (if (lipid) lipidDeclarationsOwner else metabDeclarationsOwner)(withr::local_tempdir(.local_envir = env))
    withr::defer(closeDIAStateAdapter(fixture$owner), envir = env)
    prefix <- if (lipid) "lipid" else "metab"
    config <- fixture$workflow$config_list
    lineQuiet({
        if (lipid) {
            runLipidReferenceIntensityFilter(fixture$owner, 1, 0.5, config, hydrate = FALSE)
            runLipidReferenceDuplicateResolution(fixture$owner, config, hydrate = FALSE)
        } else {
            runMetabReferenceIntensityFilter(fixture$owner, 1, 0.5, config, hydrate = FALSE)
            runMetabReferenceDuplicateResolution(fixture$owner, config, hydrate = FALSE)
        }
        commitWorkflowOmicsStoreStep(fixture$owner, paste0(prefix, "_qc_finalize"), paste0(prefix, "_qc_complete"), config,
            "QC processing complete - ready for normalization")
    })
    c(fixture, list(omic = omic, prefix = prefix, start = getWorkflowStateReference(fixture$owner)))
}

# The normalisation the tab runs, then the differential analysis.
lineRun <- function(project, settings) {
    lipid <- identical(project$omic, "lipidomics")
    owner <- project$owner
    config <- project$workflow$config_list
    step <- function(name, ...) get(sprintf("run%sReference%s", if (lipid) "Lipid" else "Metab", name))(owner, ...)
    lineQuiet({
        if (settings$itsd) step("ItsdNormalisation", "median", NULL, config, hydrate = FALSE)
        step("Log2", 1, config, hydrate = FALSE)
        step("BetweenSampleNormalisation", "cyclicloess", config, hydrate = FALSE)
        if (settings$ruv) {
            parameters <- (if (lipid) lipidDeclarationsRuvParameters else metabDeclarationsRuvParameters)()
            parameters$manual_k <- settings$k
            step("Ruv", parameters, config, hydrate = FALSE)
        }
        if (settings$correlation) {
            step("Correlation", "group", 0.5, config, hydrate = FALSE)
        } else {
            complete <- paste0(project$prefix, "_norm_complete")
            commitWorkflowOmicsStoreStep(owner, complete, complete, config, "Normalization complete (correlation filtering skipped)")
        }
        da <- step("DaAnalysis", getWorkflowStateReference(owner),
            list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0), project$workflow$contrasts_tbl)
    })
    as.data.frame(da$results[[if (lipid) "da_lipids_long" else "da_metabolites_long"]])
}

lineReset <- function(project) {
    testthat::local_mocked_bindings(showNotification = function(...) NULL, .package = "shiny")
    data <- omicNormReactiveState()
    shiny::isolate(data$post_filter_obj <- project$start)
    lineQuiet(shiny::isolate(resetOmicNorm(project$workflow, data, function(...) NULL, omicGuiConfig(project$omic))))
    expect_identical(project$owner$current_state, paste0(project$prefix, "_reset"), info = "reset precondition")
}

# What the record says, without ids and times.
lineDescription <- function(owner) {
    record <- buildWorkflowAnalysisRecord(owner)
    list(steps = lapply(record$steps, function(step) step[c("operation", "state", "variant", "step_label", "parameters",
            "outcomes", "preceded_by", "dimensions")]),
        inputs = lengths(lapply(record$steps, function(step) step$input_entity_ids)),
        ruv = workflowRuvDesignSummary(record), analyses = names(record$analyses),
        lineage = names(protIntegrationInputLineage(owner, character())))
}

lineCases <- list(
    "RUV, then without" = list(first = lineSettings(), second = lineSettings(ruv = FALSE)),
    "without RUV, then with" = list(first = lineSettings(ruv = FALSE), second = lineSettings()),
    "k = 1, then k = 2" = list(first = lineSettings(), second = lineSettings(k = 2L)),
    "internal standard, then none" = list(first = lineSettings(), second = lineSettings(itsd = FALSE)),
    "none, then internal standard" = list(first = lineSettings(itsd = FALSE, ruv = FALSE), second = lineSettings(ruv = FALSE)),
    "correlation filter, then Skip" = list(first = lineSettings(), second = lineSettings(ruv = FALSE, correlation = FALSE)))

for (omic in c("lipidomics", "metabolomics")) {
    for (case in names(lineCases)) {
        for (route in c("Reset", "run again")) {
            test_that(sprintf("%s: %s (%s): the record is that of the second run alone", omic, case, route), {
                skip_if_not(workflowOwnerCapable())
                settings <- lineCases[[case]]
                project <- lineProject(omic)
                lineRun(project, settings$first)
                if (identical(route, "Reset")) lineReset(project) else
                    lineQuiet(selectWorkflowStateReference(project$owner, paste0(project$prefix, "_qc_complete")))
                da <- lineRun(project, settings$second)
                fresh <- lineProject(project$omic)
                expected_da <- lineRun(fresh, settings$second)
                expect_identical(da, expected_da)
                said <- lineDescription(project$owner)
                expected <- lineDescription(fresh$owner)
                for (field in names(expected)) expect_identical(said[[field]], expected[[field]], info = field)
            })
        }
    }

    test_that(sprintf("%s: a Reset with nothing run again records no normalisation", omic), {
        skip_if_not(workflowOwnerCapable())
        project <- lineProject(omic)
        lineRun(project, lineSettings())
        lineReset(project)
        fresh <- lineProject(omic)
        operations <- function(owner) vapply(buildWorkflowAnalysisRecord(owner)$steps, function(step) step$operation, "")
        expect_identical(operations(project$owner), operations(fresh$owner))
    })
}

# ---- proteomics (label-free and DIA with limpa) and transcriptomics, on the fixtures of their own files ----------------

lineBorrow <- function(files) {
    env <- new.env(parent = parent.frame())
    for (file in files) {
        for (e in parse(testthat::test_path(file))) {
            if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, env)
        }
    }
    env
}
borrowed <- lineBorrow(c("test-kit225-prot-norm-reset-source.R", "test-kit276-ruv-superseded.R",
    "test-kit264-trx-export-current.R"))

lineSame <- function(manager, fresh) {
    said <- lineDescription(manager)
    expected <- lineDescription(fresh)
    for (field in names(expected)) expect_identical(said[[field]], expected[[field]], info = field)
}

for (case in list(c("manual", "skip"), c("skip", "manual"))) {
    for (route in c("Reset", "run again")) {
        test_that(sprintf("label-free: RUV %s, then %s (%s): the record is that of the second run alone", case[[1L]],
            case[[2L]], route), {
            skip_if_not(workflowOwnerCapable())
            run <- function(fixture, norm, mode) {
                borrowed$kit225Click(fixture, norm, mode)
                borrowed$kit225Correlation(fixture, norm)
            }
            start <- function(envir) {
                fixture <- borrowed$kit225Owner("LFQ", envir = envir)
                borrowed$kit225LabelFreeChain(fixture)
                fixture
            }
            project <- start(environment())
            norm <- new.env(parent = emptyenv())
            run(project, norm, case[[1L]])
            if (identical(route, "Reset")) borrowed$kit225Reset(project, norm)
            run(project, norm, case[[2L]])
            fresh <- start(environment())
            run(fresh, new.env(parent = emptyenv()), case[[2L]])
            lineSame(project$manager, fresh$manager)
        })
    }
}

for (case in list(list(c("P", "C", "K"), c("P", "C")), list(c("P", "C"), c("P", "C", "K")),
    list(c("P", "C", "R"), c("P", "C")))) {
    test_that(sprintf("DIA with limpa: %s, Reset, %s: the record is that of the second run alone", paste(case[[1L]], collapse = ""),
        paste(case[[2L]], collapse = "")), {
        borrowed$k276Need()
        project <- borrowed$k276Start("in process")
        norm <- new.env(parent = emptyenv())
        borrowed$k276Journey(project, norm, "in process", case[[1L]])
        borrowed$kit225Reset(project, norm)
        borrowed$k276Journey(project, norm, "in process", case[[2L]])
        fresh <- borrowed$k276Start("in process")
        borrowed$k276Journey(fresh, new.env(parent = emptyenv()), "in process", case[[2L]])
        lineSame(project$manager, fresh$manager)
    })
}

for (case in list(c("k264Legacy2", "k264Design"), c("k264Design", "k264Legacy2"), c("k264Legacy2", "k264Legacy1"))) {
    for (route in c("Reset", "run again")) {
        test_that(sprintf("transcriptomics: %s, then %s (%s): the record is that of the second run alone", case[[1L]],
            case[[2L]], route), {
            skip_if_not_installed("edgeR")
            corpus <- module_ci_trx_corpus()
            run <- function(project, data, inputs) borrowed$k264Run(project, data, get(inputs, borrowed), borrowed$k264Start())
            project <- module_ci_trx_project(corpus)
            data <- omicNormReactiveState()
            run(project, data, case[[1L]])
            if (identical(route, "Reset")) kit172Quiet(shiny::isolate(resetTrxNormalisation(project$owner, data,
                project$workflow$config_list, function(...) NULL, function(...) NULL, function(...) NULL)))
            run(project, data, case[[2L]])
            fresh <- module_ci_trx_project(corpus)
            run(fresh, omicNormReactiveState(), case[[2L]])
            lineSame(project$owner, fresh$owner)
        })
    }
}
