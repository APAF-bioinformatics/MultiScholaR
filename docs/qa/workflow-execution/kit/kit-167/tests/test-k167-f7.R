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

# K167C-03: k167E8Decide fails closed on missing, repeated or malformed per-unit rows (it pooled whatever was present)
decideRows <- function(units, drop = NULL, dup = NULL, bad = NULL) {
    one <- function(u) data.frame(unit = u, metric = c("e8a", "e8c", "e8b"),
        status = c("calls=100;wrong=0;events=0", "n=100;right=99", "n=100;called=1"), stringsAsFactors = FALSE)
    rows <- do.call(rbind, lapply(units, one))
    if (!is.null(drop)) rows <- rows[!(rows$unit == drop[[1L]] & rows$metric == drop[[2L]]), ]
    if (!is.null(dup)) rows <- rbind(rows, rows[rows$unit == dup, ])
    if (!is.null(bad)) rows$status[rows$unit == bad[[1L]] & rows$metric == bad[[2L]]] <- "arm_not_completed"
    p <- withr::local_tempfile(fileext = ".tsv", .local_envir = parent.frame())
    utils::write.table(rows, p, sep = "\t", quote = FALSE, row.names = FALSE)
    p
}

test_that("T-F7-3: a complete set of counted units is decided; a missing, repeated or malformed row is no result", {
    us <- sprintf("u%02d", 1:5)
    expect_identical(f7$k167E8Decide(decideRows(us), us)$e8a$n, 500L)
    expect_error(f7$k167E8Decide(decideRows(us, drop = c("u03", "e8c")), us), "no result")
    expect_error(f7$k167E8Decide(decideRows(us, dup = "u02"), us), "no result")
    expect_error(f7$k167E8Decide(decideRows(us, bad = c("u04", "e8b")), us), "no result")
    expect_error(f7$k167E8Decide(decideRows(us[1:3]), us), "no result")      # a subset of the seeds
    expect_error(f7$k167E8Decide(decideRows(us), c(us, "u02")), "repeated")
})

test_that("T-F7-4: the results note names gate-f7's exact key-level limit, not the harness's paired_t row (K167S-11)", {
    skip_if_not_installed("msrval")
    units <- c("u1", "u2")
    m <- data.frame(unit = rep(units, 3L), metric = rep(c("e8a", "e8c", "e8b"), each = 2L),
                    status = c("calls=1000;wrong=0;events=0", "calls=1000;wrong=1;events=1", "n=500;right=498", "n=500;right=499",
                               "n=100;called=1", "n=100;called=0"), stringsAsFactors = FALSE)
    path <- tempfile(fileext = ".tsv")
    utils::write.table(m, path, sep = "\t", quote = FALSE, row.names = FALSE)
    decided <- f7$k167E8Decide(path, units)
    note <- f7$k167E8Note(decided)
    expect_length(note, 4L)
    expect_match(note[[1L]], "^E8A: exact Clopper-Pearson limit over 2000 pooled keys")
    expect_match(note[[1L]], sprintf("upper limit %.6f", decided$e8a$ci_high), fixed = TRUE)
    expect_match(note[[2L]], sprintf("lower limit %.6f", decided$e8c$ci_low), fixed = TRUE)
    expect_match(note[[4L]], "paired_t row .* informational")
})
