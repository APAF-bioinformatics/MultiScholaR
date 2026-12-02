# KIT-295 scorer: a synthetic cell folder through the cell scorer and the schema check (completed and refused cells,
# a column removed, renamed or mistyped). No real data. Needs K295_ROOT and jsonlite.
root <- Sys.getenv("K295_ROOT")
if (!nzchar(root)) root <- "."
sc_dir <- file.path(root, "docs/qa/workflow-execution/kit/kit-295/scorer")
source(file.path(sc_dir, "scorer-lib.R"))
source(file.path(sc_dir, "scorer-cell.R"))

wtsv <- function(x, path) utils::write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

# 60 features F0001..F0060, 8 samples (A x 4, B x 4); feature 1 carries 0 2 4 6 | 10 12 14 16, the others are constant
mk_cell <- function(base, outcome = "completed", step = NA_character_, class = NA_character_) {
    rec <- file.path(base, "records", "run1")
    cell <- file.path(base, "cells", "run1")
    dir.create(rec, recursive = TRUE)
    dir.create(cell, recursive = TRUE)
    ids <- sprintf("F%04d", 1:60)
    samples <- paste0("s", 1:8)
    vals <- rbind(c(0, 2, 4, 6, 10, 12, 14, 16), matrix(rep(7, 59 * 8), 59L, 8L))
    colnames(vals) <- samples
    mat <- data.frame(feature_id = ids, assay = "all", vals, stringsAsFactors = FALSE, check.names = FALSE)
    da <- data.frame(feature_id = ids, assay = "all", contrast = "B-A",
                     log2fc = c(rep(1, 4), rep(0.05, 56)), p = c(rep(0.001, 4), rep(0.5, 56)),
                     s_own = c(rep(0.01, 4), rep(0.9, 56)), call_statistic = "q",
                     called_own = c(rep(TRUE, 4), rep(FALSE, 56)), mean_expression = 7, stringsAsFactors = FALSE)
    feat <- data.frame(feature_id = ids, assay = "all", in_matrix_pre_ruv = TRUE, in_matrix = TRUE, tested = TRUE)
    if (identical(outcome, "completed")) {
        wtsv(mat, file.path(cell, "matrix_pre_ruv.tsv"))
        wtsv(mat, file.path(cell, "matrix.tsv"))
        wtsv(da, file.path(cell, "da.tsv"))
        wtsv(feat, file.path(cell, "features.tsv"))
        wtsv(data.frame(run = "run1", assay = "all", contrast = "B-A", tested = 60L, significant = 4L, up = 4L,
                        down = 0L, k = NA_character_), file.path(rec, "da-counts.tsv"))
    }
    tabs <- data.frame(table = c("da.tsv", "matrix_pre_ruv.tsv", "matrix.tsv", "features.tsv"),
                       columns = c(paste(names(da), collapse = ","), paste(names(mat), collapse = ","),
                                   paste(names(mat), collapse = ","), paste(names(feat), collapse = ",")),
                       rows = c(60L, 60L, 60L, 60L), sha256 = "x", stringsAsFactors = FALSE)
    r <- list(run = "run1", set = "toy", unit = "u1", option = "none", route = "prot_lfq", induced = NULL, variant = NULL,
              design = NULL, refusal_step = step, refusal_class = class, seed = 1L, outcome = outcome,
              exit = outcome, reason = NULL, steps = NULL, hook = NULL, ruv_record = NULL, warning_classes = list(),
              pre_ruv = list(state = "x"), matrix_pre_ruv_sha256 = "abc", samples_retained = 8L,
              tables = if (identical(outcome, "completed")) tabs else list(), ruv = NULL, treat_ledger = list(),
              controls_check = NULL, controls_sha256 = NA_character_, seconds = 12.5)
    jsonlite::write_json(r, file.path(rec, "record.json"), auto_unbox = TRUE, null = "null", na = "string", digits = NA)
    list(rec = rec, cell = cell, records = file.path(base, "records"), cells = file.path(base, "cells"), ids = ids)
}

plan <- list(primary = c("A", "B"), key_mode = "feature", nuisance_type = "none", treat_lfc = 0, bootstrap = FALSE)
samples <- data.frame(sample = paste0("s", 1:8), group = rep(c("A", "B"), each = 4L), stringsAsFactors = FALSE)
truth <- data.frame(key = sprintf("F%04d", 1:60), class = c(rep("changed", 10), rep("null", 50)),
                    expected = c(rep(1, 10), rep(0, 50)), truth_status = "scored", reason = NA_character_,
                    stringsAsFactors = FALSE)
val <- function(m, measure, detail = "", assay = "all", contrast = "") {
    m$value[m$measure == measure & m$detail == detail & m$assay == assay & m$contrast == contrast]
}

test_that("a completed cell is scored: PCA separation, calls, calibration and truth accuracy", {
    base <- tempfile("k295sc")
    f <- mk_cell(base)
    m <- scScoreCell(f$rec, f$cell, plan, samples, truth = truth)
    expect_identical(m$status[m$measure == "cell_status"], "completed")
    # feature 1 = 0 2 4 6 | 10 12 14 16: SSW 40, n - G = 6; centroids 3 and 13
    expect_equal(val(m, "D_w", "option"), sqrt(40 / 6), tolerance = 1e-8)
    expect_equal(val(m, "D_b_primary", "option"), 10, tolerance = 1e-8)
    expect_equal(val(m, "S", "option"), 10 / sqrt(40 / 6), tolerance = 1e-8)
    expect_equal(val(m, "ratio_D_w"), 1, tolerance = 1e-8)
    # n = 8: LISI is not computed
    expect_match(m$status[m$measure == "lisi_group" & m$detail == "option"], "^not computed: too few samples")
    expect_equal(val(m, "calls_tested", contrast = "B-A"), 60)
    expect_equal(val(m, "calls_calls", contrast = "B-A"), 4)
    expect_equal(val(m, "p_hist", "bin01", contrast = "B-A"), 4)
    expect_equal(val(m, "p_hist", "bin11", contrast = "B-A"), 56)
    expect_match(m$status[m$measure == "pi0"], "^not computed: fewer than 100")
    expect_equal(val(m, "truth_n_true_calls", contrast = "B-A"), 4)
    expect_equal(val(m, "truth_fdp", contrast = "B-A"), 0)
    expect_equal(val(m, "truth_tpr", contrast = "B-A"), 0.4)
    expect_equal(val(m, "true_null_share", "share of the tested features that are truth nulls", contrast = "B-A"), 50 / 60)
    expect_equal(val(m, "control_calls", contrast = "B-A"), 0)
    expect_identical(m$status[m$measure == "pvca"], "no batch")
})

test_that("a refused cell yields its refusal text and no measure value, never a zero", {
    base <- tempfile("k295sc")
    f <- mk_cell(base, "refused", "normalisation", "omics_ruv_factors_refused")
    m <- scScoreCell(f$rec, file.path(base, "absent"), plan, samples, truth = truth)
    expect_identical(m$status[m$measure == "cell_status"], "not computed: refused at normalisation, omics_ruv_factors_refused")
    expect_equal(nrow(m), 4L)
    expect_false(any(m$value == 0, na.rm = TRUE))
    expect_false(any(m$measure %in% c("D_w", "S", "truth_fdp", "calls_calls")))
})

test_that("the schema check passes a well-formed run and reads no value into its output", {
    base <- tempfile("k295sc")
    f <- mk_cell(base)
    res <- scSchemaCheck(f$records, f$cells)
    expect_true(all(res$status == "ok"), info = paste(utils::capture.output(print(res[res$status != "ok", ])), collapse = "\n"))
    expect_true(any(res$file == "da.tsv" & res$column == "p"))
    expect_true(any(res$file == "record.json" & res$column == "outcome"))
    expect_true(any(res$file == "matrix_pre_ruv.tsv" & res$column == "<samples>"))
    expect_false(any(grepl("F0001|s1", unlist(res[, c("column", "expected", "status")]))))
    expect_setequal(names(res), c("scope", "run", "file", "column", "expected", "status", "n_rows", "n_bad"))
    expect_true(all(res$n_rows[res$file == "da.tsv"] == 60L))
})

test_that("the schema check fails the matching row for a removed, renamed or mistyped column", {
    base <- tempfile("k295sc")
    f <- mk_cell(base)
    path <- file.path(f$cell, "da.tsv")
    da <- scReadTsv(path)
    # removed column
    wtsv(da[, setdiff(names(da), "p")], path)
    r1 <- scSchemaCheck(f$records, f$cells)
    expect_identical(r1$status[r1$file == "da.tsv" & r1$column == "p"], "fail: column missing")
    expect_identical(r1$status[r1$file == "da.tsv" & r1$column == "log2fc"], "ok")
    expect_identical(r1$status[r1$file == "da.tsv" & r1$column == "<order>"], "fail: order")
    # renamed column
    names(da)[names(da) == "log2fc"] <- "lfc"
    wtsv(da, path)
    r2 <- scSchemaCheck(f$records, f$cells)
    expect_identical(r2$status[r2$file == "da.tsv" & r2$column == "log2fc"], "fail: column missing")
    expect_identical(r2$status[r2$file == "da.tsv" & r2$column == "lfc"], "fail: unexpected column")
    # a text value in a numeric column
    base2 <- tempfile("k295sc")
    f2 <- mk_cell(base2)
    d2 <- scReadTsv(file.path(f2$cell, "da.tsv"))
    d2$log2fc <- as.character(d2$log2fc)
    d2$log2fc[3] <- "abc"
    wtsv(d2, file.path(f2$cell, "da.tsv"))
    r3 <- scSchemaCheck(f2$records, f2$cells)
    row <- r3[r3$file == "da.tsv" & r3$column == "log2fc", ]
    expect_identical(row$status, "fail: type")
    expect_equal(row$n_bad, 1L)
    expect_identical(r3$status[r3$file == "da.tsv" & r3$column == "p"], "ok")
    # a record without a key
    rec <- jsonlite::fromJSON(file.path(f2$rec, "record.json"), simplifyVector = FALSE)
    rec$outcome <- NULL
    jsonlite::write_json(rec, file.path(f2$rec, "record.json"), auto_unbox = TRUE, null = "null", na = "string")
    r4 <- scSchemaCheck(f2$records, f2$cells)
    expect_identical(r4$status[r4$file == "record.json" & r4$column == "outcome"], "fail: key missing")
})

test_that("the schema check also reads truth tables and design sheets, extra columns allowed", {
    base <- tempfile("k295sc")
    dir.create(base)
    tp <- file.path(base, "truth.tsv")
    wtsv(cbind(truth, direction = NA_character_), tp)
    dp <- file.path(base, "design.tsv")
    wtsv(data.frame(run = paste0("r", 1:8), sample = samples$sample, group = samples$group, replicate = 1:8), dp)
    f <- mk_cell(tempfile("k295sc"))
    res <- scSchemaCheck(f$records, f$cells, tp, dp)
    expect_true(all(res$status == "ok"))
    wtsv(truth[, setdiff(names(truth), "expected")], tp)
    res2 <- scSchemaCheck(f$records, f$cells, tp, dp)
    expect_identical(res2$status[res2$file == "truth.tsv" & res2$column == "expected"], "fail: column missing")
})

test_that("the command line writes schema-check.tsv", {
    base <- tempfile("k295sc")
    f <- mk_cell(base)
    out <- file.path(base, "out")
    cmd <- file.path(R.home("bin"), "Rscript")
    log <- system2(cmd, c(shQuote(file.path(sc_dir, "scorer-run.R")), "schema-check", "--records", shQuote(f$records),
                          "--cells", shQuote(f$cells), "--out", shQuote(out), "--strict"), stdout = TRUE, stderr = TRUE)
    expect_null(attr(log, "status"), info = paste(log, collapse = "\n"))
    expect_true(file.exists(file.path(out, "schema-check.tsv")))
    chk <- utils::read.delim(file.path(out, "schema-check.tsv"))
    expect_true(all(chk$status == "ok"))
    expect_true(any(grepl("schema-check: ", log)))
})
