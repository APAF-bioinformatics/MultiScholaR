# The Normalisation page on the shared page parts: the action bar, the card and the states each
# omic passes to the shell.
library(testthat)

local({
    for (file in c("test-workflow-omics-sessions.R", "test-ux-fix2-omics-session.R")) {
        for (e in parse(testthat::test_path(file))) {
            if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, parent.frame(2L))
        }
    }
})

normLayoutOmics <- c("proteomics", "lipidomics", "metabolomics", "transcriptomics")

normLayoutUi <- function(omic) {
    as.character(switch(omic, proteomics = mod_omic_norm_ui("norm", omicGuiConfig("proteomics")$norm),
        mod_omic_norm_ui("norm", omicGuiConfig(omic)$norm)))
}

test_that("each button of the bar has one sentence and stands once on the page", {
    for (omic in normLayoutOmics) {
        config <- omicGuiConfig(omic)$norm
        html <- normLayoutUi(omic)
        filter <- "correlation_filter" %in% config$plot_tabs
        ids <- c("run_normalization", config$panels$export$button,
            if (filter) c("apply_correlation_filter", "skip_correlation_filter"),
            if (omic == "proteomics") "apply_ruv_covariates")
        count <- function(pattern) lengths(regmatches(html, gregexpr(pattern, html, fixed = TRUE)))
        for (id in ids) {
            expect_identical(count(sprintf("id=\"norm-%s\"", id)), 1L, info = paste(omic, id))
            expect_identical(count(sprintf("data-omic-why=\"norm-%s\"", id)), 1L, info = paste(omic, id))
        }
        expect_identical(count("class=\"omic-bar\""), 1L, info = omic)
        # the samples the filter removed are listed in one place (a second output of the same name stays empty)
        expect_identical(count("id=\"norm-correlation_removed_samples\""), 1L, info = omic)
        expect_identical(count("id=\"norm-reset_normalization\""), 1L, info = omic)
        expect_identical(count("data-omic-why=\"norm-reset_normalization\""), 1L, info = omic)
        expect_match(html, "data-testid=\"omic-result-card\"", fixed = TRUE, info = omic)
        if ("aesthetics" %in% names(config$panels)) expect_match(html, "Only changes how the plots look", fixed = TRUE, info = omic)
        expect_identical(count("min_pearson_correlation_threshold") > 0L, filter, info = omic)
    }
})

test_that("every omic names its state and its button to the shell, with one filled button at most", {
    for (omic in normLayoutOmics) {
        filter <- "correlation_filter" %in% omicGuiConfig(omic)$norm$plot_tabs
        rec <- new.env()
        rec$on <- rec$shown <- rec$filled <- list()
        data <- shiny::reactiveValues(normalization_complete = FALSE, correlation_filtering_complete = FALSE)
        bus <- shiny::reactiveValues(tab_status = list(quality_control = "pending"))
        shiny::testServer(normLayoutServer(omic, data, bus, rec), {
            session$flushReact()
            page <- function() shiny::isolate(bus$page_states$normalization)
            filled <- function() names(Filter(isTRUE, rec$filled))
            expect_identical(page()$state, "not_ready", info = omic)
            if ("export" %in% names(omicGuiConfig(omic)$norm$panels)) {
                expect_match(session$getOutput("reset_normalization_why"), "^Reset to Pre-Normalisation is off.")
            }
            if (filter) {
                expect_identical(session$getOutput("apply_correlation_filter_why"), "")
            }
            bus$tab_status <- list(quality_control = "complete")
            session$flushReact()
            expect_identical(page()$state, "ready", info = omic)
            expect_identical(filled(), "run_normalization", info = omic)
            if (filter) {
                expect_false(rec$shown[["apply_correlation_filter-slot"]], info = omic)
            }
            data$normalization_complete <- TRUE
            session$flushReact()
            expect_identical(page()$state, if (filter) "filter" else "done", info = omic)
            if ("export" %in% names(omicGuiConfig(omic)$norm$panels)) expect_identical(
                isTRUE(rec$on[[omicGuiConfig(omic)$norm$panels$export$button]]), omic != "proteomics", info = omic)
            if (filter) {
                expect_true(rec$shown[["skip_correlation_filter-slot"]], info = omic)
                expect_identical(filled(), if (exists("omicsCorrelationGroupModal", mode = "function"))
                    "apply_correlation_filter" else character(), info = omic)
                expect_match(as.character(session$getOutput("bar_status")$html), "Step 1 of 2 done", fixed = TRUE)
                data$correlation_filtering_complete <- TRUE
                session$flushReact()
                expect_identical(page()$state, "done", info = omic)
            }
            expect_identical(filled(), character(), info = omic)
            expect_match(as.character(session$getOutput("norm_card")$html), "Normalisation done", fixed = TRUE)
            data$normalization_complete <- FALSE
            data$correlation_filtering_complete <- FALSE
            bus$ruv_run_failed <- TRUE
            session$flushReact()
            expect_identical(page()[c("state", "variant")], list(state = "refused", variant = "ruv"), info = omic)
            expect_identical(filled(), "run_normalization", info = omic)
            expect_match(as.character(session$getOutput("norm_card")$html), "then run again.", fixed = TRUE)
            session$setInputs(reset_normalization = 1L)
            bus$ruv_run_failed <- FALSE
            session$flushReact()
            # A press that did nothing is not an undo; the reset handler says when it was one.
            expect_no_match(as.character(session$getOutput("norm_card")$html), "Undone", fixed = TRUE)
            data$normalization_complete <- TRUE
            session$flushReact()
            rec$resets <- TRUE
            session$setInputs(reset_normalization = 2L)
            expect_match(as.character(session$getOutput("norm_card")$html), "Undone. Press", fixed = TRUE)
        })
    }
})

# Proteomics saves a copy of the table at Skip and at Apply, so the two never compare equal there.
test_that("proteomics says skipped after Skip and applied after Apply", {
    data <- shiny::reactiveValues(normalization_complete = TRUE, correlation_filtering_complete = TRUE,
        post_norm_obj = "a saved table", correlation_filtered_obj = "another saved copy of it")
    bus <- shiny::reactiveValues(tab_status = list(quality_control = "complete"))
    rec <- new.env()
    rec$on <- rec$shown <- rec$filled <- list()
    shiny::testServer(normLayoutServer("proteomics", data, bus, rec), {
        session$flushReact()
        said <- function() paste(as.character(session$getOutput("bar_status")$html),
            as.character(session$getOutput("norm_card")$html))
        expect_match(said(), "Correlation filter skipped: every sample is kept.", fixed = TRUE)
        expect_no_match(said(), "applied", fixed = TRUE)
        data$correlation_threshold <- 0.5
        session$flushReact()
        expect_match(said(), "Correlation filter applied.", fixed = TRUE)
        # What Skip leaves on a session with a worker.
        data$correlation_threshold <- 0
        session$flushReact()
        expect_match(said(), "Correlation filter skipped: every sample is kept.", fixed = TRUE)
    })
})

test_that("the next line of the Normalisation page follows its state for every omic", {
    facts <- list(tab_status = NULL, ruv = FALSE, ruv_failed = FALSE, ruv_open = FALSE, filter_open = FALSE,
        normalised = FALSE, no_samples = FALSE, comparisons = 1L, outdated = character())
    for (omic in normLayoutOmics) {
        route <- if (omic == "proteomics") "DIA" else toupper(omic)
        label <- omicNormRunLabel(omicGuiConfig(omic)$norm)
        for (state in c("not_ready", "ready", "running", "done", "refused")) {
            own <- c(facts, list(page = "normalization", state = state, button = label),
                if (state == "refused") list(variant = "ruv"))
            expect_true(nzchar(omicNextStep(omic, route, own)$text), info = paste(omic, state))
        }
    }
})

test_that("where the session file is stays on the page", {
    expect_identical(omicNormSessionSavedText("/p/source/a.rds", "transcriptomics"), paste("Session saved: /p/source/a.rds.",
        "To continue later, open this project and press 'Load Filtered Session' on the Differential expression tab."))
})

test_that("a threshold that would remove every sample has a next line, with or without one that keeps samples", {
    facts <- list(tab_status = NULL, ruv = FALSE, ruv_failed = FALSE, ruv_open = FALSE, filter_open = TRUE,
        normalised = TRUE, no_samples = FALSE, comparisons = 1L, outdated = character(), page = "normalization",
        state = "refused", variant = "empty", button = "Apply Correlation Filter")
    expect_match(omicNextStep("lipidomics", "LIPIDOMICS", c(facts, list(threshold = 0.6)))$text, "0.6 or lower",
        fixed = TRUE)
    expect_match(omicNextStep("lipidomics", "LIPIDOMICS", c(facts, list(threshold = NA_real_)))$text, "press Skip",
        fixed = TRUE)
})

# A session on the page with an action that can be put on its runner.
normLayoutRunning <- function(omic, data, bus, rec) {
    function(input, output, session) {
        act <- shiny::reactiveVal(NULL)
        flag <- shiny::reactiveVal(FALSE)
        session$userData$act <- act
        session$userData$flag <- flag
        session$userData$workflow_omics_actions <- stats::setNames(list(list(step = list(active = act), sequence = flag)), omic)
        normLayoutServer(omic, data, bus, rec)(input, output, session)
    }
}

test_that("a running step is shown, and Run is off with its reason while it runs", {
    for (omic in c("proteomics", "lipidomics")) {
        data <- shiny::reactiveValues(normalization_complete = FALSE, correlation_filtering_complete = FALSE)
        bus <- shiny::reactiveValues(tab_status = list(quality_control = "complete"))
        rec <- normLayoutRecord()
        shiny::testServer(normLayoutRunning(omic, data, bus, rec), {
            session$flushReact()
            expect_true(rec$on$run_normalization, info = omic)
            session$userData$flag(TRUE)
            session$userData$act(list(operation = "normalization-ruv"))
            session$flushReact()
            expect_match(as.character(session$getOutput("bar_status")$html), "Other buttons are paused", fixed = TRUE)
            expect_identical(shiny::isolate(bus$page_states$normalization$state), "running", info = omic)
            expect_false(rec$on$run_normalization, info = omic)
            expect_match(session$getOutput("run_normalization_why"), "A step is still running.", fixed = TRUE)
            # The table is normalised before the run ends (RUV follows): the card does not say done while it runs.
            data$normalization_complete <- TRUE
            session$flushReact()
            card <- function() as.character(session$getOutput("norm_card")$html)
            expect_no_match(card(), "Normalisation done", fixed = TRUE)
            expect_match(card(), "Normalisation is running", fixed = TRUE)
            session$userData$flag(FALSE)
            session$userData$act(NULL)
            session$flushReact()
            expect_match(card(), "Normalisation done", fixed = TRUE)
        })
    }
})

test_that("before Quality control is finished Run is off with its reason, unfilled, and the card asks for no press", {
    for (omic in normLayoutOmics) {
        data <- shiny::reactiveValues(normalization_complete = FALSE, correlation_filtering_complete = FALSE)
        bus <- shiny::reactiveValues(tab_status = list(quality_control = "pending"))
        rec <- normLayoutRecord()
        shiny::testServer(normLayoutServer(omic, data, bus, rec), {
            session$flushReact()
            expect_false(rec$on$run_normalization, info = omic)
            expect_match(session$getOutput("run_normalization_why"), "Quality control is not finished.", fixed = TRUE)
            expect_identical(names(Filter(isTRUE, rec$filled)), character(), info = omic)
            expect_no_match(as.character(session$getOutput("norm_card")$html), "Press ", fixed = TRUE)
        })
    }
})

test_that("the saved session line goes at every press that changes the table, and with the normalisation", {
    data <- shiny::reactiveValues(normalization_complete = TRUE, correlation_filtering_complete = TRUE)
    bus <- shiny::reactiveValues(tab_status = list(quality_control = "complete"))
    shiny::testServer(normLayoutServer("proteomics", data, bus, normLayoutRecord()), {
        session$flushReact()
        saved <- function() {
            data$session_saved <- "/p/source/a.rds"
            session$flushReact()
        }
        presses <- c("run_normalization", "apply_correlation_filter", "skip_correlation_filter", "apply_ruv_covariates",
            "reset_normalization")
        for (i in seq_along(presses)) {
            saved()
            expect_false(is.null(session$getOutput("session_saved")$html), info = presses[[i]])
            do.call(session$setInputs, stats::setNames(list(1L), presses[[i]]))
            expect_null(shiny::isolate(data$session_saved), info = presses[[i]])
        }
        saved()
        data$normalization_complete <- FALSE
        session$flushReact()
        expect_null(shiny::isolate(data$session_saved))
    })
})

test_that("on DIA with limpa the shell hears that the filter, then the RUV factors, are still open", {
    data <- shiny::reactiveValues(normalization_complete = TRUE, correlation_filtering_complete = FALSE)
    bus <- shiny::reactiveValues(tab_status = list(quality_control = "complete"), state_manager = list(workflow_type = "DIA_LIMPA"),
        ruv_correction_selected = TRUE)
    rec <- normLayoutRecord()
    testthat::local_mocked_bindings(protNormRuvPendingForDa = function(...) TRUE)
    shiny::testServer(normLayoutServer("proteomics", data, bus, rec), {
        session$flushReact()
        expect_identical(shiny::isolate(bus$page_states$normalization$state), "filter")
        expect_false(rec$on$apply_ruv_covariates)
        expect_match(session$getOutput("apply_ruv_covariates_why"), "Apply or skip the correlation filter first.", fixed = TRUE)
        data$correlation_filtering_complete <- TRUE
        session$flushReact()
        expect_identical(shiny::isolate(bus$page_states$normalization$state), "ruv")
        expect_true(rec$on$apply_ruv_covariates)
        # After a failed computation the card names the button that computes again, not Run.
        bus$ruv_run_failed <- TRUE
        session$flushReact()
        card <- as.character(session$getOutput("norm_card")$html)
        expect_match(card, "choose no removal, then press Compute RUV-III Covariates.", fixed = TRUE)
        expect_no_match(card, "then run again", fixed = TRUE)
    })
    facts <- list(tab_status = NULL, ruv = TRUE, ruv_failed = FALSE, ruv_open = FALSE, filter_open = FALSE,
        normalised = TRUE, no_samples = FALSE, comparisons = 1L, outdated = character(), page = "normalization",
        button = "Run Normalisation & RUV")
    expect_match(omicNextStep("proteomics", "DIA_LIMPA", c(facts, list(state = "filter")))$text, "apply or skip", fixed = TRUE)
    expect_match(omicNextStep("proteomics", "DIA_LIMPA", c(facts, list(state = "ruv")))$text, "Compute RUV-III Covariates",
        fixed = TRUE)
})

test_that("an Apply at 0 is not called a Skip", {
    said <- new.env()
    said$skipped <- FALSE
    testthat::local_mocked_bindings(omicNormFilterWasSkipped = function(...) said$skipped)
    data <- shiny::reactiveValues(normalization_complete = TRUE, correlation_filtering_complete = TRUE,
        correlation_threshold = 0)
    bus <- shiny::reactiveValues(tab_status = list(quality_control = "complete"), state_update_trigger = 1)
    shiny::testServer(normLayoutServer("proteomics", data, bus, normLayoutRecord()), {
        session$flushReact()
        text <- function() paste(as.character(session$getOutput("bar_status")$html), as.character(session$getOutput("norm_card")$html))
        expect_match(text(), "Correlation filter applied.", fixed = TRUE)
        expect_match(text(), "Correlation filter: applied at 0.", fixed = TRUE)
        expect_no_match(text(), "skipped", fixed = TRUE)
        said$skipped <- TRUE
        bus$state_update_trigger <- 2
        session$flushReact()
        expect_match(text(), "Correlation filter skipped: every sample is kept.", fixed = TRUE)
    })
})

test_that("the card says the factors removed only where they are known", {
    expect_null(omicNormRuvFacts(list(ruv_optimization_results = list()), "lipidomics"))
    expect_null(omicNormRuvFacts(list(best_k = 0), "proteomics"))
    expect_identical(omicNormRuvFacts(list(best_k = 2, control_genes_index = c(TRUE, FALSE, TRUE)),
        "proteomics"), "Unwanted variation (RUV): 2 factors estimated from 2 control proteins.")
    expect_identical(omicNormRuvFacts(list(ruv_optimization_results = list(Pos = list(best_k = 2), Neg = list(best_k = 1))),
        "lipidomics"), "Unwanted variation (RUV): 2 factors in Pos, 1 factor in Neg.")
    expect_null(omicNormTableSize(list(), "lipidomics", "not a reference"))
})

test_that("the folded parts show that they open", {
    for (omic in normLayoutOmics) {
        folded <- regmatches(normLayoutUi(omic), gregexpr("<summary[^>]*>(More[^<]*|Plot Aesthetics|Why these recommendations\\?)",
            normLayoutUi(omic)))[[1L]]
        expect_gt(length(folded), 0L)
        expect_true(all(grepl("list-item", folded) & grepl("underline", folded)), info = omic)
    }
})

test_that("with only a loaded table, Run and Apply are off and say why before they are pressed", {
    testthat::local_mocked_bindings(omicNormHeadNormalised = function(...) TRUE,
        omicNormPreNormalisationStep = function(...) NULL, .package = "MultiScholaR")
    for (omic in c("lipidomics", "metabolomics", "transcriptomics")) {
        rec <- new.env()
        rec$on <- rec$shown <- rec$filled <- list()
        data <- shiny::reactiveValues(normalization_complete = TRUE, correlation_filtering_complete = FALSE)
        bus <- shiny::reactiveValues(tab_status = list(quality_control = "complete"),
            state_manager = structure(list(), class = "DIAStateAdapter"))
        shiny::testServer(normLayoutServer(omic, data, bus, rec), {
            session$flushReact()
            expect_match(session$getOutput("run_normalization_why"), "import the data again", fixed = TRUE, info = omic)
            if ("correlation_filter" %in% omicGuiConfig(omic)$norm$plot_tabs) {
                expect_match(session$getOutput("apply_correlation_filter_why"), "import the data again", fixed = TRUE,
                    info = omic)
                expect_false("apply_correlation_filter" %in% names(Filter(isTRUE, rec$filled)), info = omic)
            }
            # a result of this window's own run is filtered and run again as before
            data$post_norm_obj <- "a result"
            session$flushReact()
            expect_identical(session$getOutput("run_normalization_why"), "", info = omic)
        })
    }
})
