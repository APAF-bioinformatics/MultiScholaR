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
        expect_identical(count("id=\"norm-reset_normalization\""), 1L, info = omic)
        expect_identical(count("data-omic-why=\"norm-reset_normalization\""), 1L, info = omic)
        expect_match(html, "data-testid=\"omic-result-card\"", fixed = TRUE, info = omic)
        if ("aesthetics" %in% names(config$panels)) expect_match(html, "Only changes how the plots look", fixed = TRUE, info = omic)
        expect_identical(count("min_pearson_correlation_threshold") > 0L, filter, info = omic)
    }
})

#' The page's server alone, on plain reactive values; what it shows, hides and fills is recorded.
normLayoutServer <- function(omic, norm_data, bus, rec) {
    function(input, output, session) {
        registerOmicNormPage(input, output, session, bus, norm_data, omic, omicGuiConfig(omic)$norm,
            toggle = function(id, condition) rec$on[[id]] <- condition,
            show = function(id, condition) rec$shown[[id]] <- condition,
            mark = function(id, class, condition) if (endsWith(id, "-slot")) rec$filled[[sub("-slot$", "", id)]] <- condition)
    }
}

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
            expect_identical(page()$state, "done", info = omic)
            if ("export" %in% names(omicGuiConfig(omic)$norm$panels)) expect_identical(
                isTRUE(rec$on[[omicGuiConfig(omic)$norm$panels$export$button]]), omic != "proteomics", info = omic)
            if (filter) {
                expect_true(rec$shown[["skip_correlation_filter-slot"]], info = omic)
                expect_identical(filled(), if (exists("omicsCorrelationGroupModal", mode = "function"))
                    "apply_correlation_filter" else character(), info = omic)
                expect_match(as.character(session$getOutput("bar_status")$html), "Step 1 of 2 done", fixed = TRUE)
                data$correlation_filtering_complete <- TRUE
                session$flushReact()
            }
            expect_identical(filled(), character(), info = omic)
            expect_match(as.character(session$getOutput("norm_card")$html), "Normalisation done", fixed = TRUE)
            data$normalization_complete <- FALSE
            data$correlation_filtering_complete <- FALSE
            bus$ruv_run_failed <- TRUE
            session$flushReact()
            expect_identical(page()[c("state", "variant")], list(state = "refused", variant = "ruv"), info = omic)
            expect_identical(filled(), "run_normalization", info = omic)
            session$setInputs(reset_normalization = 1L)
            bus$ruv_run_failed <- FALSE
            session$flushReact()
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
