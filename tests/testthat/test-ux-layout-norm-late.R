# Before and after a run on a table whose Quality control steps were left out. Synthetic data only.
library(testthat)

for (part in parse(testthat::test_path("test-kit244-limpa-pass-through.R")))
    if (is.call(part) && identical(part[[1L]], as.name("<-"))) eval(part)

lateImported <- function(envir = parent.frame()) {
    fixture <- kit244Owner("LFQ", envir = envir)
    kit244Commit(fixture, "protein_s4_initial", fixture$original)
    fixture
}

lateRead <- function(omic, bus, data = shiny::reactiveValues(normalization_complete = FALSE,
    correlation_filtering_complete = FALSE)) {
    rec <- normLayoutRecord()
    out <- NULL
    shiny::testServer(normLayoutServer(omic, data, bus, rec), {
        session$flushReact()
        out <<- list(run = isTRUE(rec$on$run_normalization), bar = as.character(session$getOutput("bar_status")$html),
            card = as.character(session$getOutput("norm_card")$html))
    })
    out
}

test_that("a record that cannot be read leaves the tab's own rule, and is logged", {
    fixture <- lateImported()
    said <- character()
    testthat::local_mocked_bindings(readDIALineageRecord = function(...) NULL)
    testthat::local_mocked_bindings(log_warn = function(...) said <<- c(said, paste(...)), .package = "logger")
    expect_identical(protNormQcTable(fixture$manager)$ready, NA)
    expect_match(said[[1L]], "its saved record could not be read", fixed = TRUE)
    for (status in c("complete", "pending")) {
        shown <- lateRead("proteomics", shiny::reactiveValues(tab_status = list(quality_control = status),
            state_manager = fixture$manager, state_update_trigger = 0))
        expect_identical(shown$run, status == "complete", info = status)
    }
})

test_that("while a step runs, Run is off and no step is named as not applied", {
    testthat::local_mocked_bindings(workflowSessionRunningStep = function(session) {
        list(label = "Quality control", operation = "protein_intensity_filter")
    })
    fixture <- lateImported()
    for (omic in c("proteomics", "lipidomics", "metabolomics", "transcriptomics")) {
        shown <- lateRead(omic, shiny::reactiveValues(tab_status = list(quality_control = "complete"),
            state_manager = if (omic == "proteomics") fixture$manager, state_update_trigger = 0))
        expect_false(shown$run, info = omic)
        for (part in shown[c("bar", "card")]) {
            expect_no_match(part, "Not applied", fixed = TRUE)
            expect_no_match(part, ">Ready<", fixed = TRUE)
            expect_no_match(part, "Press Run", fixed = TRUE)
        }
    }
})

test_that("a protein ID on two rows stops the run in plain words that name Duplicate Removal", {
    fixture <- kit244Owner("LFQ")
    object <- fixture$original
    table <- object@protein_quant_table
    table[[object@protein_id_column]][[2L]] <- table[[object@protein_id_column]][[1L]]
    object@protein_quant_table <- table
    kit244Commit(fixture, "protein_s4_initial", object)
    norm <- new.env(parent = emptyenv())
    out <- kit244FullPress(fixture, norm, mode = "skip")
    expect_identical(out$classes, "prot_norm_duplicate_ids")
    expect_identical(norm$run_reason, protNormDuplicateIdText())
    expect_match(protNormDuplicateIdText(), "Duplicate Removal", fixed = TRUE)
})
