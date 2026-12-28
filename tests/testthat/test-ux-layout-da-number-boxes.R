# The number boxes of the Differential abundance page: the usual range under each box, and only what the analysis or its
# table cannot use is refused.

test_that("a box refuses only what cannot be used", {
    problem <- MultiScholaR:::omicDaBoxProblem
    # fold change: an empty box stops the run of every omic; proteomics' result also takes no negative cutoff
    expect_match(problem("treat_lfc_cutoff", NA_real_, FALSE), "You entered: nothing")
    expect_null(problem("treat_lfc_cutoff", -1, FALSE))
    expect_match(problem("treat_lfc_cutoff", -1, TRUE), "of at least 0. You entered: -1")
    expect_null(problem("treat_lfc_cutoff", 7, TRUE))
    # threshold: refused only in proteomics
    expect_null(problem("da_q_val_thresh", 5, FALSE))
    expect_null(problem("da_q_val_thresh", NA_real_, FALSE))
    expect_match(problem("da_q_val_thresh", 5, TRUE), "from 0 to 1. You entered: 5")
    expect_match(problem("da_q_val_thresh", NA_real_, TRUE), "You entered: nothing")
    # top N
    expect_null(problem("heatmap_top_n", NA_real_, FALSE))
    expect_match(problem("heatmap_top_n", 2.5, FALSE), "whole number")
    expect_null(problem("heatmap_top_n", 2, FALSE))
    expect_match(problem("heatmap_top_n", 0, TRUE), "from 1 to 10,000")
    # rows
    expect_match(problem("table_max_rows", -1, FALSE), "at least 0")
    expect_null(problem("table_max_rows", NA_real_, FALSE))
    expect_null(problem("table_max_rows", -1, TRUE))
    expect_match(problem("table_max_rows", NA_real_, TRUE), "You entered: nothing")
    # before the browser has sent the box, nothing is said
    expect_null(problem("table_max_rows", NULL, TRUE))
})

test_that("the run is off for the two boxes it reads, never for transcriptomics", {
    reason <- MultiScholaR:::omicDaRunBoxProblem
    da <- list(threshold = list(label = "FDR threshold:"), lfc = list(label = "Log Fold-Change Cutoff:"),
        tabs = c(table = "Table"), views = list(table = list(max_rows = 1000)), nouns = c(top_n = "Top N:"))
    empty <- list(da_q_val_thresh = 0.05, treat_lfc_cutoff = NA_real_)
    expect_identical(reason(empty, da, list(omic_type = "lipidomics")),
        "Log Fold-Change Cutoff: Enter a number. You entered: nothing.")
    expect_null(reason(empty, da, list(omic_type = "transcriptomics")))
    expect_identical(reason(list(da_q_val_thresh = 2, treat_lfc_cutoff = 0), da, NULL),
        "FDR threshold: Enter a number from 0 to 1. You entered: 2.")
    expect_null(reason(list(da_q_val_thresh = 0.05, treat_lfc_cutoff = 0), da, NULL))
})

test_that("each box has a line under it that gives the usual range and then the refusal", {
    da <- list(threshold = list(label = "FDR threshold:", value = 0.05, min = 0.001, max = 0.2),
        lfc = list(label = "Log Fold-Change Cutoff:", value = 0, min = 0, max = 2), tabs = c(table = "Table"),
        views = list(table = list(max_rows = 1000)), nouns = c(top_n = "Top N:"), plugins = list(x = 1))
    module <- function(id) shiny::moduleServer(id, function(input, output, session) {
        MultiScholaR:::registerOmicDaBoxLines(output, input, da, NULL)
    })
    shiny::testServer(module, {
        session$setInputs(da_q_val_thresh = 0.5, treat_lfc_cutoff = 0, table_max_rows = 1000)
        expect_match(output$da_q_val_thresh_line$html, "Usual range 0.001 to 0.2. Usual value 0.05.", fixed = TRUE)
        expect_match(output$da_q_val_thresh_line$html, "it is used as entered", fixed = TRUE)
        session$setInputs(da_q_val_thresh = 5)
        expect_match(output$da_q_val_thresh_line$html, "Enter a number from 0 to 1. You entered: 5.", fixed = TRUE)
    })
})
