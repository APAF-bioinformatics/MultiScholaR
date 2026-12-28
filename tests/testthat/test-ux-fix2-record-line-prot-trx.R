# Setup and purpose: helper-ux-fix2-record-line.R.
library(testthat)

# ---- proteomics (label-free and DIA with limpa) and transcriptomics, on the fixtures of their own files ----------------
borrowed <- lineBorrow(c("test-kit225-prot-norm-reset-source.R", "test-kit276-ruv-superseded.R",
    "test-kit264-trx-export-current.R"))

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
            if (identical(route, "Reset")) {
                testthat::local_mocked_bindings(showNotification = function(...) NULL, .package = "shiny")
                # The page shows diagnostics of the run that the Reset is about to undo.
                shiny::isolate(data$ruv_diagnostics <- list(after = list(cheap = list(state = "undone"))))
                kit172Quiet(shiny::isolate(resetOmicNormHandler(project$workflow, data, function(...) NULL,
                    omicGuiConfig("transcriptomics"))))
                expect_null(shiny::isolate(data$ruv_diagnostics)$after)
            }
            run(project, data, case[[2L]])
            fresh <- module_ci_trx_project(corpus)
            run(fresh, omicNormReactiveState(), case[[2L]])
            lineSame(project$owner, fresh$owner, character())
        })
    }
}
