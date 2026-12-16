# B6: gate F7 reads the lifecycle's metrics.tsv for per-unit E8a, E8c and E8b rows of the lifecycle
# seed with their call and event counts; a missing row is named and the exit is non-zero (a planted
# missing-row case, K167P-09). Written before the gate.

f7 <- k167Source("gate-f7.R")

metricsRows <- function(unit = "u06", drop = NULL) {
    rows <- data.frame(
        ticket = "KIT-167", dataset = "ds_sf370", truth_id = "primary", unit = unit, contrast = "main",
        arm = "map", assay = "all", view = "own", class = NA, call_rule = NA,
        metric = c("e8a", "e8c", "e8b"), statistic_class = "threshold_count",
        value = c(0.002, 0.97, 0.03), method = NA, form = NA, scope = NA, ci_low = NA, ci_high = NA,
        achieved_level = NA, n_units = NA, unit_kind = "unit", B = NA, seed = NA, na_share = NA,
        status = c("calls=900;wrong=2;events=1", "n=1000;right=970", "n=170;called=5"),
        primary = FALSE, family = NA, blinded = TRUE, stringsAsFactors = FALSE)
    if (!is.null(drop)) rows <- rows[rows$metric != drop, ]
    rows
}
write <- function(rows) {
    p <- withr::local_tempfile(fileext = ".tsv", .local_envir = parent.frame())
    utils::write.table(rows, p, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    p
}

test_that("T-F7-1: all three per-unit rows with counts pass", {
    r <- f7$k167F7(write(metricsRows()), lifecycle_unit = "u06")
    expect_true(r$pass)
    expect_identical(r$missing, character())
})

test_that("T-F7-2: a missing E8c row is named and fails; so is a row without counts", {
    r <- f7$k167F7(write(metricsRows(drop = "e8c")), lifecycle_unit = "u06")
    expect_false(r$pass)
    expect_identical(r$missing, "e8c")
    nocount <- metricsRows()
    nocount$status[1L] <- "ok"
    r2 <- f7$k167F7(write(nocount), lifecycle_unit = "u06")
    expect_false(r2$pass)
    expect_identical(r2$missing, "e8a")
    r3 <- f7$k167F7(write(metricsRows(unit = "u01")), lifecycle_unit = "u06")
    expect_false(r3$pass)
    expect_setequal(r3$missing, c("e8a", "e8c", "e8b"))
})
