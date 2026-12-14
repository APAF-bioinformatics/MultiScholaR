# KIT-295 scorer: synthetic cell folders through the cell scorer, the plan runner and the schema check. No real data.
# Needs K295_ROOT, jsonlite and digest.
root <- Sys.getenv("K295_ROOT")
if (!nzchar(root)) root <- "."
sc_dir <- file.path(root, "docs/qa/workflow-execution/kit/kit-295/scorer")
source(file.path(sc_dir, "scorer-lib.R"))
source(file.path(sc_dir, "scorer-cell.R"))
source(file.path(sc_dir, "scorer-set.R"))

wtsv <- function(x, path) utils::write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
IDS <- sprintf("F%04d", 1:60)
g8 <- rep(c("A", "B"), each = 4L)
b8 <- c(1, 1, 2, 2, 1, 1, 2, 2)
y8 <- 3 * (g8 == "B") + 2 * (b8 == 2) + rep(c(1, -1), 4L)
rows60 <- function(v) { m <- matrix(rep(v, each = 60L), nrow = 60L); colnames(m) <- paste0("s", seq_along(v)); m }
put_matrix <- function(path, vals, assay = "all", label = NULL) {
    x <- data.frame(feature_id = sprintf("F%04d", seq_len(nrow(vals))), assay = assay, stringsAsFactors = FALSE)
    if (!is.null(label)) x$label <- label
    wtsv(cbind(x, as.data.frame(vals)), path)
}
toy_da <- function(assay = "all") {
    data.frame(feature_id = IDS, assay = assay, contrast = "B-A", log2fc = c(rep(1, 4), rep(0.05, 56)),
               p = c(rep(0.001, 4), rep(0.5, 56)), s_own = c(rep(0.01, 4), rep(0.9, 56)), call_statistic = "q",
               called_own = c(rep(TRUE, 4), rep(FALSE, 56)), mean_expression = 7, stringsAsFactors = FALSE)
}
put_record <- function(rec, cell, ruv_record = NULL, outcome = "completed", step = NA_character_, class = NA_character_,
                       option = "none") {
    dir.create(rec, recursive = TRUE, showWarnings = FALSE)
    tabs <- NULL
    if (identical(outcome, "completed")) {
        fs <- list.files(cell, "[.]tsv$", full.names = TRUE)
        tabs <- data.frame(table = basename(fs), columns = vapply(fs, function(f) paste(names(utils::read.delim(f, nrows = 1L, check.names = FALSE)), collapse = ","), ""),
                           rows = vapply(fs, function(f) length(readLines(f)) - 1L, 1L),
                           sha256 = vapply(fs, function(f) digest::digest(file = f, algo = "sha256"), ""), stringsAsFactors = FALSE)
        rownames(tabs) <- NULL
    }
    r <- list(run = basename(rec), set = "toy", unit = "u1", option = option, route = "prot_lfq", induced = NULL, variant = NULL,
              design = NULL, refusal_step = step, refusal_class = class, seed = 1L, outcome = outcome, exit = outcome,
              reason = NULL, steps = NULL, hook = NULL, ruv_record = ruv_record, warning_classes = list(),
              pre_ruv = list(state = "x"), matrix_pre_ruv_sha256 = "abc", samples_retained = 8L,
              tables = if (is.null(tabs)) list() else tabs, ruv = NULL, treat_ledger = list(), controls_check = NULL,
              controls_sha256 = NA_character_, seconds = 12.5)
    jsonlite::write_json(r, file.path(rec, "record.json"), auto_unbox = TRUE, null = "null", na = "string", digits = NA)
}
# one cell: pre, mat, optional display and W (a W1 column of w per sample)
# one informative feature (0 2 4 6 | 10 12 14 16), 59 constant ones: D_w = sqrt(40 / 6), D_b = 10
toy_pre <- local({ m <- rbind(c(0, 2, 4, 6, 10, 12, 14, 16), matrix(7, 59L, 8L)); colnames(m) <- paste0("s", 1:8); m })
mk_cell <- function(base, run, pre = toy_pre, mat = pre, disp = NULL, w = NULL, da = toy_da(),
                    ruv_record = NULL, option = "none", assay = "all") {
    cell <- file.path(base, "cells", run)
    rec <- file.path(base, "records", run)
    dir.create(cell, recursive = TRUE, showWarnings = FALSE)
    put_matrix(file.path(cell, "matrix_pre_ruv.tsv"), pre, assay)
    put_matrix(file.path(cell, "matrix.tsv"), mat, assay)
    if (!is.null(disp)) put_matrix(file.path(cell, "matrix_display.tsv"), disp, assay, label = "display; not what is tested")
    if (!is.null(w)) {
        wtsv(data.frame(assay = assay, design = "groups_all_features", k = 1L, controls_n = NA, controls_share = NA,
                        features_tested = nrow(pre), fallback = "none", sample = colnames(pre), factor = "W1", w = w,
                        stringsAsFactors = FALSE), file.path(cell, "ruv.tsv"))
    }
    wtsv(da, file.path(cell, "da.tsv"))
    wtsv(data.frame(feature_id = IDS, assay = assay, in_matrix_pre_ruv = TRUE, in_matrix = TRUE, tested = TRUE), file.path(cell, "features.tsv"))
    dir.create(rec, recursive = TRUE, showWarnings = FALSE)
    wtsv(data.frame(run = run, assay = assay, contrast = "B-A", tested = 60L, significant = 4L, up = 4L, down = 0L, k = NA_character_),
         file.path(rec, "da-counts.tsv"))
    put_record(rec, cell, ruv_record, option = option)
    list(rec = rec, cell = cell, records = file.path(base, "records"), cells = file.path(base, "cells"))
}
samples <- data.frame(sample = paste0("s", 1:8), group = g8, stringsAsFactors = FALSE)
truth <- data.frame(key = IDS, class = c(rep("changed", 10), rep("null", 50)), expected = c(rep(1, 10), rep(0, 50)),
                    truth_status = "scored", reason = NA_character_, stringsAsFactors = FALSE)
plan0 <- list(option = "none", option_class = "none", primary = c("A", "B"), key_adapter = "identity", treat_lfc = 0,
              truths = list(list(id = "truth", mode = "standard", frame_rule = "uncentred", complete_null = TRUE)))
val <- function(m, measure, detail = "", assay = "all", contrast = "") {
    m$value[m$measure == measure & m$detail == detail & m$assay == assay & m$contrast == contrast]
}
st <- function(m, measure, detail = "", assay = "all", contrast = "") {
    m$status[m$measure == measure & m$detail == detail & m$assay == assay & m$contrast == contrast]
}

test_that("a completed none cell is scored: PCA separation, calls, calibration and truth accuracy", {
    f <- mk_cell(tempfile("k295sc"), "run1")
    m <- scScoreCell(f$rec, f$cell, plan0, samples, truth = truth)
    expect_identical(m$status[m$measure == "cell_status"], "completed")
    expect_equal(val(m, "D_w", "option"), sqrt(40 / 6), tolerance = 1e-8)
    expect_equal(val(m, "D_b_primary", "option"), 10, tolerance = 1e-8)
    expect_equal(val(m, "S", "option"), 10 / sqrt(40 / 6), tolerance = 1e-8)
    expect_equal(val(m, "ratio_D_w"), 1, tolerance = 1e-8)
    expect_equal(val(m, "k_assay"), 0)
    expect_match(st(m, "lisi_group", "option"), "^not computed: too few samples")
    expect_equal(val(m, "calls_tested", contrast = "B-A"), 60)
    expect_equal(val(m, "calls_calls", contrast = "B-A"), 4)
    expect_equal(val(m, "p_hist", "bin01", contrast = "B-A"), 4)
    expect_equal(val(m, "p_hist", "bin11", contrast = "B-A"), 56)
    expect_match(st(m, "pi0", contrast = "B-A"), "^not computed: fewer than 100")
    expect_equal(val(m, "truth_n_true_calls", "truth", contrast = "B-A"), 4)
    expect_equal(val(m, "truth_fdp", "truth", contrast = "B-A"), 0)
    expect_equal(val(m, "truth_tpr", "truth", contrast = "B-A"), 0.4)
    expect_equal(val(m, "true_null_share", "share of the tested features that are truth nulls", contrast = "B-A"), 50 / 60)
    expect_equal(val(m, "control_calls", contrast = "B-A"), 0)
    expect_match(st(m, "silhouette_batch", "option"), "no batch")
})

test_that("a refused cell yields its refusal text and no measure value, never a zero", {
    base <- tempfile("k295sc")
    put_record(file.path(base, "records", "r1"), NULL, outcome = "refused", step = "normalisation", class = "omics_ruv_factors_refused")
    m <- scScoreCell(file.path(base, "records", "r1"), file.path(base, "absent"), plan0, samples, truth = truth)
    expect_identical(m$status[m$measure == "cell_status"], "not computed: refused at normalisation, omics_ruv_factors_refused")
    expect_equal(nrow(m), 4L)
    expect_false(any(m$value == 0, na.rm = TRUE))
    expect_false(any(m$measure %in% c("D_w", "S", "truth_fdp", "calls_calls")))
})

test_that("SC-02: the option class comes from the plan, the test values and W follow it", {
    pre <- rows60(y8)
    corrected <- rows60(2 * (b8 == 2) + rep(c(1, -1), 4L))          # no group effect
    wv <- as.numeric(b8 == 2)
    rr <- list(k_proteomics = list(best_k = "1"))
    pl <- function(cls) utils::modifyList(plan0, list(option = "groups_all_features", option_class = cls))
    # correcting: the test values are matrix.tsv
    a <- mk_cell(tempfile("k295sc"), "a", pre = pre, mat = corrected, ruv_record = rr, option = "groups_all_features")
    ma <- scScoreCell(a$rec, a$cell, pl("correcting"), samples)
    expect_equal(val(ma, "partial_r2_group", "option"), 0, tolerance = 1e-10)
    expect_equal(val(ma, "partial_r2_group", "baseline"), 18 / 34, tolerance = 1e-10)
    expect_equal(val(ma, "k_assay"), 1)
    # w_in_model without a display: the test values are matrix_pre_ruv.tsv, W from ruv.tsv
    b <- mk_cell(tempfile("k295sc"), "b", pre = pre, mat = corrected, w = wv, ruv_record = rr, option = "groups_all_features")
    mb <- scScoreCell(b$rec, b$cell, pl("w_in_model"), samples)
    expect_equal(val(mb, "partial_r2_group", "option"), 18 / 26, tolerance = 1e-10)
    expect_true(any(grepl("^sensitivity", mb$detail[mb$measure == "D_w"])))
    # w_in_model with no W in the outputs: never the W-less model
    c0 <- mk_cell(tempfile("k295sc"), "c", pre = pre, mat = corrected, ruv_record = rr, option = "groups_all_features")
    mc <- scScoreCell(c0$rec, c0$cell, pl("w_in_model"), samples)
    expect_identical(st(mc, "partial_r2", "option"), "not computed: W not in the outputs")
    expect_identical(st(mc, "sensitivity"), "not computed: W not in the outputs")
    expect_false(any(mc$measure == "partial_r2_group" & mc$detail == "option"))
    expect_identical(st(mc, "pca_status"), "computed")
    # a display table with W: the PCA matrix is the display, the test values are matrix.tsv
    d <- mk_cell(tempfile("k295sc"), "d", pre = pre, mat = pre, disp = 0.5 * pre, w = wv, ruv_record = rr, option = "groups_all_features")
    md <- scScoreCell(d$rec, d$cell, pl("w_in_model"), samples)
    expect_equal(val(md, "ratio_D_w"), 0.5, tolerance = 1e-8)
    expect_equal(val(md, "partial_r2_group", "option"), 18 / 26, tolerance = 1e-10)
    # the class is the plan's, not the files': the same files read as correcting use matrix.tsv for the PCA
    me <- scScoreCell(d$rec, d$cell, pl("correcting"), samples)
    expect_equal(val(me, "ratio_D_w"), 1, tolerance = 1e-8)
    expect_error(scScoreCell(d$rec, d$cell, pl("bogus"), samples), "unknown option class")
})

test_that("SC-01 and SC-11: k per assay, the refused-assay note and the labels", {
    base <- tempfile("k295sc")
    pre <- toy_pre
    cell <- file.path(base, "cells", "two")
    dir.create(cell, recursive = TRUE)
    two <- rbind(data.frame(feature_id = IDS, assay = "pos", as.data.frame(pre), stringsAsFactors = FALSE),
                 data.frame(feature_id = IDS, assay = "neg", as.data.frame(pre), stringsAsFactors = FALSE))
    wtsv(two, file.path(cell, "matrix_pre_ruv.tsv"))
    wtsv(two, file.path(cell, "matrix.tsv"))
    wtsv(rbind(toy_da("pos"), toy_da("neg")), file.path(cell, "da.tsv"))
    wtsv(data.frame(feature_id = c(IDS, IDS), assay = rep(c("pos", "neg"), each = 60), in_matrix_pre_ruv = TRUE, in_matrix = TRUE, tested = TRUE),
         file.path(cell, "features.tsv"))
    put_record(file.path(base, "records", "two"), cell, list(k_omics = list(k = "1", factors = list(pos = list(k = "1")))),
               option = "groups_all_features")
    pl <- utils::modifyList(plan0, list(option = "groups_all_features", option_class = "correcting", linear_label = TRUE,
                                        controls_tested_label = TRUE))
    m <- scScoreCell(file.path(base, "records", "two"), cell, pl, samples)
    expect_equal(val(m, "k_assay", assay = "pos"), 1)
    expect_equal(val(m, "k_assay", assay = "neg"), 0)
    expect_identical(m$detail[m$measure == "assay_note" & m$assay == "neg"], "refused assay: kept without RUV, scored with k = 0")
    expect_false(any(m$measure == "assay_note" & m$assay == "pos"))
    expect_true(any(m$measure == "partial_r2_label" & m$detail == "linear approximation of the test's model"))
    expect_true(any(m$measure == "control_calls_label" & m$detail == "used to estimate W: few calls by construction"))
    # k per assay reaches S_df: pos n - G - k = 5, neg k = 0 gives 6; both computed
    expect_equal(val(m, "D_w_df", "option", assay = "pos"), val(m, "D_w_df", "option", assay = "neg") * sqrt(6 / 5), tolerance = 1e-8)
    # supplied controls the option leaves out are not tested
    pl2 <- utils::modifyList(pl, list(controls_untested = TRUE))
    m2 <- scScoreCell(file.path(base, "records", "two"), cell, pl2, samples)
    expect_match(m2$status[m2$measure == "control_calls" & m2$assay == "pos"], "^not tested: the option leaves them out")
    expect_false(any(m2$measure == "control_calls_label"))
})

test_that("SC-08 and SC-09: nuisance columns, PVCA of option, baseline and sensitivity, lowercase design samples", {
    set.seed(3)
    n <- 48L
    grp <- rep(c("A", "B"), each = 24L)
    bat <- rep(1:4, 12L)
    eff <- c(0, 3, -3, 6)[bat]
    vals <- t(vapply(1:120, function(i) eff * stats::rnorm(1, 1, 0.1) + stats::rnorm(n, 0, 0.5), numeric(n)))
    colnames(vals) <- paste0("s", 1:n)
    des <- data.frame(sample = toupper(colnames(vals)), group = grp, batch = paste0("b", bat), stringsAsFactors = FALSE)
    da <- toy_da()
    f <- mk_cell(tempfile("k295sc"), "big", pre = vals, mat = vals, w = stats::rnorm(n), da = da, ruv_record = list(k_proteomics = list(best_k = "1")),
                 option = "groups_all_features")
    pl <- utils::modifyList(plan0, list(option = "groups_all_features", option_class = "w_in_model", nuisance_cols = "batch",
                                        nuisance_types = "categorical", batch_main = "batch"))
    m <- scScoreCell(f$rec, f$cell, pl, des)
    expect_identical(m$status[m$measure == "samples_matched"], "computed")
    expect_identical(m$detail[m$measure == "samples_matched"], "lowercased")
    for (side in c("option", "baseline", "sensitivity")) {
        expect_gt(val(m, "pvca_batch", side), 0.5)
    }
    expect_true(any(m$measure == "pvca_label" & m$detail == "two-level group: weakly estimated random effect"))
    expect_equal(val(m, "partial_r2_q", "option"), 3)
    expect_equal(val(m, "partial_r2_df_resid", "baseline"), n - 5)
    expect_true(is.finite(val(m, "lisi_batch", "option")))
    expect_equal(val(m, "lisi_batch_perfect_mixing", "option"), 4)
    # a design that misses a matrix column: not computed, no abort
    miss <- scScoreCell(f$rec, f$cell, pl, des[-1, ])
    expect_match(miss$status[miss$measure == "samples_matched"], "^not computed: 1 of 48 matrix samples have no design row")
    expect_false(any(miss$measure == "D_w"))
})

# ---- the plan runner, the set layer and the plan checks ------------------------------------------------------------

mk_set <- function() {
    base <- tempfile("k295set")
    for (r in c("base", "opt", "d1")) mk_cell(base, r, option = if (r == "opt") "groups_all_features" else "none",
                                               ruv_record = if (r == "opt") list(k_proteomics = list(best_k = "1")))
    dsg <- file.path(base, "design.tsv")
    wtsv(data.frame(run = paste0("r", 1:8), sample = toupper(samples$sample), group = g8, replicate = 1:8, stringsAsFactors = FALSE), dsg)
    td <- file.path(base, "truth", "truth")
    dir.create(td, recursive = TRUE)
    wtsv(truth, file.path(td, "B-A.tsv"))
    cmf <- file.path(base, "cmap.tsv")
    writeLines(c("set\tapp_contrast\ttruth_contrast", "toy\tB-A\tB-A"), cmf)
    plan <- data.frame(run = c("base", "opt", "d1"), set = "toy", unit = c("u1", "u1", "u2"), option = c("none", "groups_all_features", "none"),
                       route = "prot_lfq", option_class = c("none", "correcting", "none"), baseline_run = c("base", "base", "d1"),
                       design_file = dsg, primary = "A,B", key_adapter = "identity", level = "L", band = "prot", n_samples = "8",
                       truth_dir = file.path(base, "truth"), truth_ids = "truth", truth_complete_null = "TRUE", contrast_map = cmf,
                       primary_contrast = "B-A", full_run = c("", "", "base"), stringsAsFactors = FALSE)
    list(base = base, plan = plan, records = file.path(base, "records"), cells = file.path(base, "cells"))
}

test_that("SC-10: scScoreRuns scores a folder of runs in one process and writes the set-level files", {
    s <- mk_set()
    out <- file.path(s$base, "out")
    m <- scScoreRuns(s$plan, s$records, s$cells, out)
    for (f in c("metrics.tsv", "set-summary.tsv", "ks-level.tsv", "agreement.tsv", "subsample.tsv", "subsample-summary.tsv",
                "set-unpaired.tsv", "exemplar.tsv", "table-twin.tsv")) expect_true(file.exists(file.path(out, f)), info = f)
    twin <- utils::read.delim(file.path(out, "table-twin.tsv"))
    expect_equal(nrow(twin), 3L)
    expect_true(all(twin$status == "completed"))
    b <- twin[twin$run == "base", ]
    expect_equal(c(b$n_calls, b$false_calls, b$true_calls, b$tpr_denominator), c(4, 0, 4, 10))
    expect_equal(b$tpr, 0.4)
    o <- twin[twin$run == "opt", ]
    expect_equal(o$k, 1)
    expect_equal(o$S_df_ratio, (10 / sqrt(40 / 5)) / (10 / sqrt(40 / 6)), tolerance = 1e-8)
    sub <- utils::read.delim(file.path(out, "subsample.tsv"))
    expect_equal(sub$jaccard, 1)
    ag <- utils::read.delim(file.path(out, "agreement.tsv"))
    expect_equal(nrow(ag), 1L)
    expect_equal(ag$jaccard, 1)
    expect_identical(utils::read.delim(file.path(out, "exemplar.tsv"))$band, "prot")
    # a run whose partner is not in the folder is listed, not scored
    s2 <- mk_set()
    unlink(file.path(s2$cells, "base"), recursive = TRUE)
    unlink(file.path(s2$records, "base"), recursive = TRUE)
    out2 <- file.path(s2$base, "out")
    m2 <- scScoreRuns(s2$plan, s2$records, s2$cells, out2)
    un <- utils::read.delim(file.path(out2, "set-unpaired.tsv"))
    expect_true("d1" %in% un$run)
    expect_true(any(m2$measure == "scorer_error" & m2$run == "base"))
    expect_match(m2$status[m2$measure == "scorer_error" & m2$run == "base"][[1L]], "^not computed: scorer error")
})

test_that("the blind schema check: hashes by class, design samples, truth-key coverage and contrast labels, counts only", {
    s <- mk_set()
    res <- scPlanChecks(s$plan, s$records, s$cells)
    get <- function(run, what) res[res$run == run & grepl(what, res$column, fixed = TRUE), , drop = FALSE]
    # none: matrix equals matrix_pre_ruv (the same table); correcting with equal hashes fails
    expect_identical(get("base", "hash vs matrix_pre_ruv")$status, "ok")
    expect_identical(get("opt", "hash vs matrix_pre_ruv")$status, "fail: table hash identical")
    # design samples are uppercase in the design file, lowercase in the matrix
    expect_identical(get("base", "design samples vs matrix columns")$status, "ok")
    expect_identical(get("base", "sample name match")$status, "ok")
    expect_identical(get("base", "contrast labels in the contrast map")$status, "ok")
    cov <- get("base", "truth-key coverage")
    expect_equal(c(cov$n_rows, cov$n_bad), c(60, 0))
    inn <- get("base", "tested features in the truth")
    expect_equal(c(inn$n_rows, inn$n_bad), c(60, 0))
    expect_identical(res$status[res$run == "base" & grepl("truth file of a mapped contrast", res$column)], "ok")
    expect_false(any(grepl("F0001", unlist(res))))
    # a design that misses a sample, a contrast label that is not mapped, a truth file that is absent
    wtsv(utils::read.delim(s$plan$design_file[[1L]], colClasses = "character")[-1, ], s$plan$design_file[[1L]])
    writeLines(c("set\tapp_contrast\ttruth_contrast", "toy\tX-Y\tX-Y"), s$plan$contrast_map[[1L]])
    r2 <- scPlanChecks(s$plan, s$records, s$cells)
    x <- r2[r2$run == "base" & r2$column == "design samples vs matrix columns", ]
    expect_identical(x$status, "fail: 1 of 8 matrix columns unmatched")
    expect_equal(x$n_bad, 1L)
    expect_identical(r2$status[r2$run == "base" & r2$column == "contrast labels in the contrast map"], "fail: 1 label(s) not mapped")
    expect_identical(r2$status[r2$run == "base" & r2$column == "truth file of a mapped contrast"], "fail: truth file absent")
    # the same through the schema check of the records and tables
    base_res <- scSchemaCheck(s$records, s$cells)
    expect_true(all(base_res$status == "ok"), info = paste(utils::capture.output(print(base_res[base_res$status != "ok", ])), collapse = "\n"))
})

test_that("the schema check fails the matching row for a removed, renamed or mistyped column, a missing key, and checks truth and design files", {
    f <- mk_cell(tempfile("k295sc"), "run1")
    path <- file.path(f$cell, "da.tsv")
    da <- scReadTsv(path)
    wtsv(da[, setdiff(names(da), "p")], path)
    r1 <- scSchemaCheck(f$records, f$cells)
    expect_identical(r1$status[r1$file == "da.tsv" & r1$column == "p"], "fail: column missing")
    expect_identical(r1$status[r1$file == "da.tsv" & r1$column == "log2fc"], "ok")
    expect_identical(r1$status[r1$file == "da.tsv" & r1$column == "<order>"], "fail: order")
    names(da)[names(da) == "log2fc"] <- "lfc"
    wtsv(da, path)
    r2 <- scSchemaCheck(f$records, f$cells)
    expect_identical(r2$status[r2$file == "da.tsv" & r2$column == "lfc"], "fail: unexpected column")
    f2 <- mk_cell(tempfile("k295sc"), "run1")
    d2 <- scReadTsv(file.path(f2$cell, "da.tsv"))
    d2$log2fc <- as.character(d2$log2fc)
    d2$log2fc[3] <- "abc"
    wtsv(d2, file.path(f2$cell, "da.tsv"))
    row <- scSchemaCheck(f2$records, f2$cells)
    row <- row[row$file == "da.tsv" & row$column == "log2fc", ]
    expect_identical(row$status, "fail: type")
    expect_equal(row$n_bad, 1L)
    rec <- jsonlite::fromJSON(file.path(f2$rec, "record.json"), simplifyVector = FALSE)
    rec$outcome <- NULL
    jsonlite::write_json(rec, file.path(f2$rec, "record.json"), auto_unbox = TRUE, null = "null", na = "string")
    r4 <- scSchemaCheck(f2$records, f2$cells)
    expect_identical(r4$status[r4$file == "record.json" & r4$column == "outcome"], "fail: key missing")
    base <- tempfile("k295sc")
    dir.create(base)
    tp <- file.path(base, "truth.tsv")
    wtsv(cbind(truth, direction = NA_character_), tp)
    dp <- file.path(base, "design.tsv")
    wtsv(data.frame(run = paste0("r", 1:8), sample = samples$sample, group = g8, replicate = 1:8), dp)
    f3 <- mk_cell(tempfile("k295sc"), "run1")
    expect_true(all(scSchemaCheck(f3$records, f3$cells, tp, dp)$status == "ok"))
    wtsv(truth[, setdiff(names(truth), "expected")], tp)
    r5 <- scSchemaCheck(f3$records, f3$cells, tp, dp)
    expect_identical(r5$status[r5$file == "truth.tsv" & r5$column == "expected"], "fail: column missing")
})

test_that("the command line writes schema-check.tsv with the plan checks and scores a plan", {
    s <- mk_set()
    out <- file.path(s$base, "out")
    cmd <- file.path(R.home("bin"), "Rscript")
    pf <- file.path(s$base, "plan.tsv")
    wtsv(s$plan, pf)
    log <- system2(cmd, c(shQuote(file.path(sc_dir, "scorer-run.R")), "schema-check", "--records", shQuote(s$records), "--cells", shQuote(s$cells),
                          "--plan", shQuote(pf), "--out", shQuote(out)), stdout = TRUE, stderr = TRUE)
    expect_null(attr(log, "status"), info = paste(log, collapse = "\n"))
    chk <- utils::read.delim(file.path(out, "schema-check.tsv"))
    expect_true(any(chk$scope == "plan"))
    expect_true(any(grepl("schema-check: ", log)))
    out2 <- file.path(s$base, "out2")
    log2 <- system2(cmd, c(shQuote(file.path(sc_dir, "scorer-run.R")), "score", "--plan", shQuote(pf), "--records", shQuote(s$records),
                           "--cells", shQuote(s$cells), "--out", shQuote(out2)), stdout = TRUE, stderr = TRUE)
    expect_null(attr(log2, "status"), info = paste(log2, collapse = "\n"))
    expect_true(file.exists(file.path(out2, "table-twin.tsv")))
})

test_that("P2-03: in quartet_rna and tl4 the TPR interval is written and the FDP interval is not; in standard both", {
    f <- mk_cell(tempfile("k295sc"), "run1")
    for (md in c("quartet_rna", "tl4", "standard")) {
        pl <- plan0; pl$bootstrap <- TRUE; pl$seed <- 1L; pl$truths[[1L]]$mode <- md
        m <- scScoreCell(f$rec, f$cell, pl, samples, truth = truth)
        expect_equal(any(m$measure == "truth_tpr_lower_feature_resampling"), TRUE, info = md)
        expect_equal(any(m$measure == "truth_fdp_lower_feature_resampling"), identical(md, "standard"), info = md)
    }
})

test_that("P2-15: tested rows with an unmapped: key are counted, and the true-null status carries n", {
    base <- tempfile("k295sc"); f <- mk_cell(base, "run1")
    da <- utils::read.delim(file.path(f$cell, "da.tsv"), colClasses = "character", na.strings = character(), quote = "")
    da$feature_id[1:3] <- paste0("unmapped:", da$feature_id[1:3])
    utils::write.table(da, file.path(f$cell, "da.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    pl <- plan0; pl$truths[[1L]]$complete_null <- FALSE
    m <- scScoreCell(f$rec, f$cell, pl, samples, truth = truth)
    expect_equal(val(m, "n_unmapped_keys", assay = ""), 3)
    expect_equal(val(m, "truth_n_unmapped", "truth", contrast = "B-A"), 3)
    expect_match(st(m, "true_null_share", "share of the tested features that are truth nulls", contrast = "B-A"), "(3 tested features have no unique truth key)", fixed = TRUE)
})

test_that("VAL-545: recall at precision is written for k160, k161, k161share and not for k161fold or other modes; 2 targets x 3 rows", {
    f <- mk_cell(tempfile("k295sc"), "run1")
    for (id in c("k160", "k161", "k161share", "k161fold")) {
        pl <- plan0; pl$truths[[1L]]$id <- id
        m <- scScoreCell(f$rec, f$cell, pl, samples, truth = truth)
        has <- any(m$measure == "truth_recall_at_precision")
        expect_equal(has, id != "k161fold", info = id)
        if (has) {
            expect_equal(sum(m$measure == "truth_recall_at_precision"), 2L, info = id)
            expect_setequal(m$detail[m$measure == "truth_recall_at_precision"], c("0.98", "0.95"))
            expect_equal(sum(m$measure == "truth_recall_at_precision_n_called"), 2L)
        }
        expect_false(any(m$measure == "scorer_error"), info = id)       # no failure disturbs the other measures
    }
    pl <- plan0; pl$truths[[1L]]$id <- "k161"; pl$truths[[1L]]$mode <- "tl4"
    expect_false(any(scScoreCell(f$rec, f$cell, pl, samples, truth = truth)$measure == "truth_recall_at_precision"))
})

test_that("D4-02: a w_in_model cell whose assay has k 0 is scored with no W and labelled k 0, never 'W not in the outputs'", {
    pre <- rows60(y8)
    rr0 <- list(k_proteomics = list(best_k = "0"))
    z <- mk_cell(tempfile("k295sc"), "z", pre = pre, mat = pre, ruv_record = rr0, option = "groups_all_features")
    pz <- utils::modifyList(plan0, list(option = "groups_all_features", option_class = "w_in_model"))
    mz <- scScoreCell(z$rec, z$cell, pz, samples)
    expect_equal(val(mz, "k_assay"), 0)
    expect_equal(val(mz, "partial_r2_group", "option"), 18 / 34, tolerance = 1e-10)       # the none model on these values
    expect_false(any(grepl("W not in the outputs", mz$status)))
    expect_true(any(mz$measure == "w_status" & grepl("k 0", mz$detail, fixed = TRUE)))
    expect_true(any(grepl("k 0", mz$detail[mz$measure == "D_w"], fixed = TRUE)))
    # k above 0 with no W stays "not computed" (the other test above)
    rr1 <- list(k_proteomics = list(best_k = "1"))
    y1 <- mk_cell(tempfile("k295sc"), "y", pre = pre, mat = pre, ruv_record = rr1, option = "groups_all_features")
    expect_identical(st(scScoreCell(y1$rec, y1$cell, pz, samples), "partial_r2", "option"), "not computed: W not in the outputs")
})

test_that("R1 (KIT-295 run 3): scScoreRuns writes pca-scores.tsv for the cells the plan marks pca_export, and only for them", {
    s <- mk_set()
    s$plan$pca_export <- c("TRUE", "TRUE", "FALSE")
    out <- file.path(s$base, "out")
    scScoreRuns(s$plan, s$records, s$cells, out)
    f <- file.path(out, "pca-scores.tsv")
    expect_true(file.exists(f))
    skip_if(!file.exists(f))
    p <- utils::read.delim(f, colClasses = "character")
    expect_true(all(c("set", "unit", "option", "sample", "group", "PC1", "PC2", "var_share_PC1", "var_share_PC2", "n_samples_retained", "n_common_features") %in% names(p)))
    expect_setequal(unique(p$option), c("none", "groups_all_features"))
    expect_identical(unique(p$unit), "u1")
    expect_true(all(p$n_samples_retained == "8"))
    # without the column no file is written
    s2 <- mk_set()
    out2 <- file.path(s2$base, "out")
    scScoreRuns(s2$plan, s2$records, s2$cells, out2)
    expect_false(file.exists(file.path(out2, "pca-scores.tsv")))
})
