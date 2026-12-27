# G1-27: the results table's buttons save the page on screen and say so; a table cut by "Max Rows" says so.

g127Widget <- function(rows, max_rows) {
    long <- data.frame(metabolite_id = paste0("m", seq_len(rows)), metabolite_name = "x", assay = "a", comparison = "B_vs_A",
        friendly_name = "B_vs_A", logFC = 1, raw_pvalue = 0.01, fdr_value_bh = 0.02, significant = "Up")
    calls <- NULL
    omicDaTableWidget(long, "B_vs_A", "All", "all", 0.05, 0, max_rows,
        list(id = "metabolite_id", label = "metabolite_name", fold_change = "logFC", pvalue = "raw_pvalue",
            significance = "fdr_value_bh"),
        datatableFactory = function(...) calls <<- list(...), formatRoundFactory = function(x, ...) x,
        formatStyleFactory = function(x, ...) x, styleEqualFactory = function(...) NULL, formatSignifFactory = function(x, ...) x)
    calls
}

test_that("G1-27: the buttons are named for the page they save", {
    expect_identical(vapply(g127Widget(5L, 100)$options$buttons, function(button) button$text %||% button, ""),
        c("Copy this page", "CSV (this page)", "Excel (this page)"))
})

test_that("G1-27: a table cut by Max Rows says how many rows there are", {
    expect_identical(g127Widget(2314L, 1000)$caption,
        "Showing the first 1,000 of 2,314 rows. Raise Max Rows to see more; Download All Results has every row.")
    expect_null(g127Widget(100L, 100)$caption)
})
