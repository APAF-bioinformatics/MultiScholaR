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

# ---- KIT-435: the per-feature export (accuracy figure) -------------------------------------------------------------------------
# Synthetic inputs only. Tests 1, 2 and 5 fail on the harness before KIT-435 (the functions, the plan column and `features_dir` do not exist); the regression test
# (test 3) records, on the earlier harness, the sha256 of every output file of an unflagged run and holds the later harness to them.

k435_truth_small <- data.frame(key = c("k_pos", "k_null", "k_oth", "k_exc"), class = c("changed", "null", "near_equal", "changed"),
                               expected = c(1, 0, NA, 2), truth_status = c("scored", "scored", "scored", "excluded"), reason = NA_character_,
                               species = c("human", "human", "ecoli", NA), stringsAsFactors = FALSE)
k435_da_small <- data.frame(key = c("k_pos", "k_null", "k_oth", "k_exc", "k_abs", NA, "unmapped:x9", "k_pos", "k_untested"),
                            feature_id = c("a", "b", "c", "d", "e", "f", "g", "h", "i"),
                            log2fc = c(1.1, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 9, 0.7), p = c(0.001, 0.5, 0.2, 0.3, 0.4, 0.5, 0.6, 0.01, NA),
                            called = c(TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, TRUE, FALSE),
                            adj_p = c(0.012, 0.61, 0.62, 0.63, 0.64, 0.65, 0.66, 0.67, NA), stringsAsFactors = FALSE)
k435_meta <- list(run = "r1", set = "toy", unit = "u1", route = "prot_lfq", option = "none", variant = "N1", design = "A")

test_that("KIT-435 test 1: scFeatureLfcRows gives one row per tested feature with its role and truth columns; the adjusted p is the table's own", {
    f <- get0("scFeatureLfcRows")
    expect_true(is.function(f))
    skip_if(!is.function(f))
    r <- f(k435_da_small, k435_truth_small, k435_meta, "all", "B-A", "A-B", -1L, "truth")
    expect_identical(names(r), c("run", "set", "unit", "route", "option", "variant", "design", "assay", "contrast", "truth_contrast", "orientation", "truth_id",
                                 "feature_key", "truth_status", "role", "truth_class", "species", "expected", "theta", "log2fc", "p", "adj_p", "called"))
    expect_equal(nrow(r), 8L)                                   # the untested feature (NA p) is not a row
    expect_identical(r$role, c("positive", "null", "other", "excluded", "absent", "unmapped", "unmapped", "duplicate"))
    expect_equal(r$adj_p, k435_da_small$adj_p[1:8])             # the BH value of the app's table, not recomputed
    expect_true(all(r$orientation == -1L))
    expect_identical(unique(r$truth_contrast), "A-B")
    expect_identical(r$truth_class[1:4], c("changed", "null", "near_equal", "changed"))
    expect_identical(r$species[1:3], c("human", "human", "ecoli"))
    expect_equal(r$expected[1:4], c(1, 0, NA, 2))               # verbatim: NA where the truth defines none
    expect_equal(r$theta[1:3], c(1, 0, NA))                     # the scorer's value: a null with no expected value reads 0
    expect_true(is.na(r$feature_key[[6L]]))
    expect_identical(r$feature_key[[7L]], "unmapped:x9")
    # without the rows that have no truth row: counted
    r2 <- f(k435_da_small, k435_truth_small, k435_meta, "all", "B-A", "A-B", -1L, "truth", include_absent = FALSE)
    expect_equal(nrow(r2), 7L)
    expect_equal(attr(r2, "n_absent_omitted"), 1L)
    # no tested feature: no row, the columns stay
    r0 <- f(k435_da_small[9L, ], k435_truth_small, k435_meta, "all", "B-A", "A-B", 1L, "truth")
    expect_equal(nrow(r0), 0L)
    expect_identical(names(r0), names(r))
})

mk435_set <- function(reverse = FALSE, two_truths = FALSE, species = FALSE) {
    s <- mk_set()
    td <- file.path(s$base, "truth", "truth")
    tt <- truth
    if (species) tt$species <- c(rep("human", 40L), rep("ecoli", 20L))
    if (reverse) {
        unlink(file.path(td, "B-A.tsv"))
        wtsv(tt, file.path(td, "A-B.tsv"))
        writeLines(c("set\tapp_contrast\ttruth_contrast", "toy\tB-A\tA-B"), file.path(s$base, "cmap.tsv"))
    } else if (species) wtsv(tt, file.path(td, "B-A.tsv"))
    if (two_truths) {
        td2 <- file.path(s$base, "truth", "second")
        dir.create(td2, recursive = TRUE)
        wtsv(tt, file.path(td2, if (reverse) "A-B.tsv" else "B-A.tsv"))
        s$plan$truth_ids <- "truth,second"
        s$plan$truth_modes <- "standard,standard"
        s$plan$truth_complete_null <- "TRUE,TRUE"
    }
    s
}
k435_run <- function(s, flags, features = TRUE) {
    s$plan$export_features <- flags
    out <- file.path(s$base, "out")
    fd <- file.path(s$base, "features")
    m <- if (features) scScoreRuns(s$plan, s$records, s$cells, out, features_dir = fd) else scScoreRuns(s$plan, s$records, s$cells, out)
    list(m = m, out = out, fd = fd, s = s)
}

test_that("KIT-435 test 2: scScoreRuns writes the feature file for the flagged cells only, to the private folder and never to the output; a reversed contrast and two truth ids are looped", {
    expect_true("features_dir" %in% names(formals(scScoreRuns)))
    skip_if(!"features_dir" %in% names(formals(scScoreRuns)))
    s <- mk435_set(reverse = TRUE, two_truths = TRUE)
    r <- k435_run(s, c("TRUE", "FALSE", "FALSE"))
    f <- file.path(r$fd, "feature-lfc-toy-prot_lfq.tsv")
    expect_true(file.exists(f))
    skip_if(!file.exists(f))
    x <- utils::read.delim(f, colClasses = c(feature_key = "character"), na.strings = c("NA", ""))
    expect_identical(sort(unique(x$run)), "base")                # the cells that were not flagged leave no row
    expect_identical(sort(unique(x$truth_id)), c("second", "truth"))
    expect_equal(nrow(x), 120L)                                  # 60 tested features x two truth ids
    expect_true(all(x$orientation == -1L))
    expect_identical(unique(x$truth_contrast), "A-B")
    da <- toy_da()
    expect_equal(x$log2fc[x$truth_id == "truth"], -da$log2fc[match(x$feature_key[x$truth_id == "truth"], da$feature_id)])   # the sign of the truth contrast
    expect_equal(x$adj_p[x$truth_id == "truth"], da$s_own[match(x$feature_key[x$truth_id == "truth"], da$feature_id)])
    expect_identical(unique(x$variant), "N1"); expect_identical(unique(x$design), "A")
    # the output folder holds no per-feature file; the status names every flagged cell and truth id
    expect_length(list.files(r$out, "^feature-lfc-"), 0L)
    st <- utils::read.delim(file.path(r$out, "feature-export-status.tsv"), colClasses = "character")
    expect_identical(sort(paste(st$run, st$truth_id, st$status)), c("base second exported", "base truth exported"))
    # no plan column: no file, no status
    s2 <- mk_set()
    out2 <- file.path(s2$base, "out"); fd2 <- file.path(s2$base, "features")
    scScoreRuns(s2$plan, s2$records, s2$cells, out2, features_dir = fd2)
    expect_false(dir.exists(fd2) && length(list.files(fd2)) > 0L)
    expect_false(file.exists(file.path(out2, "feature-export-status.tsv")))
    # a flagged cell with no private folder is not exported and says so
    r3 <- k435_run(mk_set(), c("TRUE", "FALSE", "FALSE"), features = FALSE)
    st3 <- utils::read.delim(file.path(r3$out, "feature-export-status.tsv"), colClasses = "character")
    expect_identical(st3$status, "not exported")
})

test_that("KIT-435 test 3 (regression, not fail-first): with the flag absent or FALSE every output file of scScoreRuns is byte for byte what the earlier harness wrote", {
    sha_of <- function(flag) {
        s <- mk_set()
        if (!is.null(flag)) s$plan$export_features <- flag
        out <- file.path(s$base, "out")
        scScoreRuns(s$plan, s$records, s$cells, out)
        fs <- sort(list.files(out, recursive = TRUE))
        data.frame(file = fs, sha256 = vapply(fs, function(x) digest::digest(file = file.path(out, x), algo = "sha256"), ""), stringsAsFactors = FALSE, row.names = NULL)
    }
    a <- sha_of(NULL)
    expect_identical(sha_of(NULL), a)                           # deterministic within one process
    if ("export_features" %in% names(SC_PLAN_OPTIONAL)) expect_identical(sha_of(c("FALSE", "FALSE", "FALSE")), a)
    outp <- Sys.getenv("K435_SHA_OUT")
    if (nzchar(outp)) {
        if (!grepl("^/", outp)) outp <- file.path(Sys.getenv("K295_ROOT"), outp)  # test_file() changes the working directory
        dir.create(outp, recursive = TRUE, showWarnings = FALSE)
        utils::write.table(a, file.path(outp, "scorer-output-sha256.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    }
    base_f <- file.path(sc_dir, "tests", "k435-regression-base.tsv")
    if (file.exists(base_f)) expect_identical(a, utils::read.delim(base_f, colClasses = "character", stringsAsFactors = FALSE))
})

test_that("KIT-435 test 5: an export error in one cell leaves its metrics unchanged, lists it as not exported, and the other cells and the job are untouched; no half file is left", {
    expect_true("features_dir" %in% names(formals(scScoreRuns)))
    skip_if(!"features_dir" %in% names(formals(scScoreRuns)))
    s0 <- mk_set()
    plain <- scScoreRuns(s0$plan, s0$records, s0$cells, tempfile("k435plain"))
    s <- mk_set()
    withr::local_options(k295.test.export_fail = "opt")
    r <- k435_run(s, c("TRUE", "TRUE", "FALSE"))
    st <- utils::read.delim(file.path(r$out, "feature-export-status.tsv"), colClasses = "character")
    expect_identical(st$status[st$run == "opt"], "not exported")
    expect_identical(st$status[st$run == "base"], "exported")
    expect_identical(st$error_class[st$run == "opt"], "simpleError")
    expect_true(nzchar(st$message_sha256[st$run == "opt"]))
    x <- utils::read.delim(file.path(r$fd, "feature-lfc-toy-prot_lfq.tsv"))
    expect_identical(unique(x$run), "base")
    expect_length(list.files(r$fd, "[.]part$"), 0L)
    # the metrics of the failing cell are those of an unflagged run (no scorer_error row)
    expect_false(any(r$m$measure == "scorer_error"))
    key <- function(m) paste(m$run, m$measure, m$assay, m$contrast, m$detail, m$value, m$status)
    expect_identical(sort(key(r$m)), sort(key(plain)))
})

test_that("KIT-435: scFeatureAggregates counts a known fixture; the centred call count is the Benjamini-Hochberg count of 'log ratio = the human median' per class", {
    f <- get0("scFeatureAggregates")
    expect_true(is.function(f))
    skip_if(!is.function(f))
    key <- c(paste0("h", 1:5), paste0("e", 1:3), "a1", "a2")
    d <- data.frame(key = key, feature_id = key, log2fc = c(0.5, 0.5, 0.5, 0.9, 0.1, 2.5, -1, 0.55, 5, 0.5), p = 0.01, called = FALSE, adj_p = 0.02,
                    mean_expr = 20.5, stringsAsFactors = FALSE)
    tr <- data.frame(key = key[1:8], class = c(rep("null", 5), rep("changed", 3)), expected = c(rep(0, 5), rep(2, 3)), truth_status = "scored", reason = NA,
                     species = c(rep("human", 5), rep("ecoli", 3)), stringsAsFactors = FALSE)
    mm <- list(status = "computed", se = rep(0.1, 10), df = rep(1e6, 10))
    a <- f(d, tr, k435_meta, "all", "B-A", "truth", mm)
    cen <- a$centred
    expect_equal(cen$offset[cen$class == "human"], 0.5)
    g <- function(cls, col) cen[[col]][cen$class == cls]
    expect_equal(c(g("human", "n_tested"), g("ecoli", "n_tested"), g("not_scored", "n_tested")), c(5L, 3L, 2L))
    expect_equal(c(g("human", "n_called_centred"), g("ecoli", "n_called_centred"), g("not_scored", "n_called_centred")), c(2L, 2L, 1L))
    expect_equal(c(g("human", "n_up"), g("ecoli", "n_up"), g("not_scored", "n_up")), c(1L, 1L, 1L))
    expect_equal(c(g("human", "n_down"), g("ecoli", "n_down"), g("not_scored", "n_down")), c(1L, 1L, 0L))
    expect_true(all(cen$n_in_family == cen$n_tested))
    expect_true(all(grepl("^post hoc [(]declared 2026-12-16", cen$label)))
    # the bins: the three human features at 0.5 share one bin; every feature is in exactly one bin; no key and no feature id anywhere
    expect_equal(sum(a$bins$n), 10L)
    expect_equal(a$bins$n[a$bins$class == "human" & abs(a$bins$lfc_lo - 0.5) < 1e-9], 3L)
    expect_equal(sum(a$grid$n), 10L)
    for (tb in a[c("bins", "grid", "centred")]) expect_false(any(c("feature_key", "feature_id", "key") %in% names(tb)))
    # the edges: below the range is -Inf, above it the upper edge
    ex <- f(data.frame(key = c("h1", "h2"), feature_id = c("h1", "h2"), log2fc = c(-7, 7), p = 0.5, called = FALSE, adj_p = 0.5, mean_expr = c(-1, 45), stringsAsFactors = FALSE),
            tr, k435_meta, "all", "B-A", "truth", NULL)
    expect_equal(sort(ex$bins$lfc_lo), c(-Inf, 6))
    expect_equal(sort(ex$grid$expr_lo), c(-Inf, 40))
    expect_true(all(grepl("^not computed", ex$centred$status)))     # no moderated table: the count is not computed, never a guess
    expect_true(all(is.na(ex$centred$n_called_centred)))
})

test_that("KIT-435: scMatchModerated takes the coefficient that reproduces the raw p and refuses otherwise", {
    f <- get0("scMatchModerated")
    expect_true(is.function(f))
    skip_if(!is.function(f))
    da <- toy_da()
    mod <- data.frame(feature_id = da$feature_id, coef = "B-A", estimate = da$log2fc, se = 0.1, t = stats::qt(1 - da$p / 2, 30), df_total = 30, stringsAsFactors = FALSE)
    mm <- f(da, mod)
    expect_identical(mm$status, "computed")
    expect_identical(mm$coef, "B-A")
    expect_equal(mm$n_checked, 60L)
    expect_equal(mm$se, rep(0.1, 60L)); expect_equal(mm$df, rep(30, 60L))
    # a second coefficient first: the matching one is found
    mod2 <- rbind(transform(mod, coef = "A-B", t = t * 0.5), mod)
    expect_identical(f(da, mod2)$coef, "B-A")
    # a p that the fit does not reproduce, or a missing feature: not computed
    bad <- mod; bad$t[1L] <- bad$t[1L] * 1.5
    expect_match(f(da, bad)$status, "^not computed: moderated check failed")
    expect_match(f(da, mod[-1L, ])$status, "^not computed: moderated check failed")
    expect_match(f(da, NULL)$status, "^not computed: no moderated table")
    expect_true(all(is.na(f(da, bad)$se)))
})

# KIT-435 D-03 (b): a cell whose DA table is the real limma fit of its own matrix (60 features, 8 samples, one NA), so that the scorer's refit can reproduce it
# `ebayes`: how the table is made (the app's installed settings are trend and robust TRUE). `recorded`: the analysis record of the cell: "absent" (a readable record with
# no eBayes entry, as the real cells have), NULL (no record file), or c(trend, robust) (recorded in the DA parameters).
k435_limma_cell <- function(s, batch = FALSE, perturb = FALSE, ebayes = c(TRUE, TRUE), recorded = "absent") {
    set.seed(435)
    mat <- matrix(stats::rnorm(60L * 8L, 20, 1), 60L, 8L, dimnames = list(NULL, paste0("s", 1:8)))
    mat[1:10, g8 == "B"] <- mat[1:10, g8 == "B"] + 1
    mat[5L, 2L] <- NA_real_
    X <- stats::model.matrix(~ 0 + factor(g8))
    colnames(X) <- c("A", "B")
    if (batch) { X <- cbind(X, b2 = as.numeric(b8 == 2)) }
    fit <- limma::eBayes(limma::contrasts.fit(limma::lmFit(mat, X), limma::makeContrasts(B - A, levels = X)), trend = ebayes[[1L]], robust = ebayes[[2L]])
    da <- toy_da()
    da$log2fc <- unname(fit$coefficients[, 1L])
    da$p <- unname(fit$p.value[, 1L])
    if (perturb) da$p[1:5] <- da$p[1:5] * 1.5
    mk_cell(s$base, "base", mat = mat, da = da)
    rf <- file.path(s$records, "base", "analysis-record.json")
    if (!is.null(recorded)) {
        pars <- list(list(name = "formula", value = list(type = "character", value = "~ 0 + group", length = 1L)))
        if (is.logical(recorded)) pars <- c(pars, list(list(name = "eBayes_trend", value = list(type = "logical", value = recorded[[1L]], length = 1L)),
                                                       list(name = "eBayes_robust", value = list(type = "logical", value = recorded[[2L]], length = 1L))))
        jsonlite::write_json(list(schema = "x", analyses = list(differential_abundance = list(operation = "DA-contrast-output", parameters = pars, model = list(model = "limma")))),
                             rf, auto_unbox = TRUE, null = "null")
    } else unlink(rf)
    list(fit = fit, da = da, se = unname(fit$stdev.unscaled[, 1L] * sqrt(fit$s2.post)), df = rep(fit$df.total, length.out = 60L))
}

test_that("KIT-435 D-03 (b): scRefitModerated refits the cell's matrix by group; the check reproduces the table's raw p, and a table of another model fails it", {
    f <- get0("scRefitModerated")
    expect_true(is.function(f))
    skip_if(!is.function(f))
    skip_if(!requireNamespace("limma", quietly = TRUE))
    s <- mk435_set(species = TRUE)
    lc <- k435_limma_cell(s)
    cell <- file.path(s$cells, "base")
    g_all <- stats::setNames(g8, paste0("s", 1:8))
    mod <- f(cell, g_all, "B-A", TRUE, TRUE)
    expect_setequal(names(mod), c("feature_id", "coef", "estimate", "se", "t", "df_total"))
    expect_equal(nrow(mod), 60L)
    d <- scNormaliseDa(scReadTsv(file.path(cell, "da.tsv")))
    mm <- scMatchModerated(d, mod)
    expect_identical(mm$status, "computed")
    expect_identical(mm$coef, "B-A")
    expect_lt(mm$max_rel_dev, 1e-6)
    expect_equal(mm$se, lc$se)
    expect_equal(mm$df, lc$df)
    # the ids of the DA table are the remapped keys; the matrix keeps the app's ids: da-app.tsv gives the map
    tb <- scReadTsv(file.path(cell, "da.tsv"))
    wtsv(tb, file.path(cell, "da-app.tsv"))
    tb$feature_id <- paste0("K:", tb$feature_id)
    wtsv(tb, file.path(cell, "da.tsv"))
    mod2 <- f(cell, g_all, "B-A", TRUE, TRUE)
    expect_true(all(startsWith(mod2$feature_id, "K:")))
    expect_identical(scMatchModerated(scNormaliseDa(scReadTsv(file.path(cell, "da.tsv"))), mod2)$status, "computed")
    # a DA table of another model (batch in the model) is not reproduced by the group-only refit
    s2 <- mk435_set(species = TRUE)
    k435_limma_cell(s2, batch = TRUE)
    cell2 <- file.path(s2$cells, "base")
    mm2 <- scMatchModerated(scNormaliseDa(scReadTsv(file.path(cell2, "da.tsv"))), f(cell2, g_all, "B-A", TRUE, TRUE))
    expect_match(mm2$status, "^not computed: moderated check failed")
    expect_true(all(is.na(mm2$se)))
})

test_that("KIT-435: the Cox-style cell writes aggregates only (no feature key, no feature id, no per-feature file), with the centred count of the refit of its own table", {
    expect_true("features_dir" %in% names(formals(scScoreRuns)))
    skip_if(!"features_dir" %in% names(formals(scScoreRuns)))
    skip_if(!requireNamespace("limma", quietly = TRUE))
    s <- mk435_set(species = TRUE)
    lc <- k435_limma_cell(s)
    r <- k435_run(s, c("aggregate", "FALSE", "FALSE"))
    expect_length(list.files(r$out, "^feature-lfc-"), 0L)
    expect_false(file.exists(file.path(r$fd, "feature-lfc-toy-prot_lfq.tsv")))
    fs <- file.path(r$out, c("feature-agg-toy-prot_lfq-bins.tsv", "feature-agg-toy-prot_lfq-grid.tsv", "feature-agg-toy-prot_lfq-centred.tsv"))
    expect_true(all(file.exists(fs)))
    skip_if(!all(file.exists(fs)))
    for (p in fs) {
        txt <- paste(readLines(p), collapse = "\n")
        expect_false(grepl("F00[0-9][0-9]", txt))
        expect_false(any(c("feature_key", "feature_id", "key") %in% names(utils::read.delim(p))))
    }
    chk <- utils::read.delim(file.path(r$out, "feature-export-moderated-check.tsv"), colClasses = "character")
    expect_identical(chk$status, "computed")
    cen <- utils::read.delim(fs[[3L]])
    # the same count from the definition: offset = median of log2fc - theta over the human features, t = (log2fc - offset) / se of the refit, its df, BH over the 60 features
    lfc <- lc$da$log2fc
    theta <- c(rep(1, 10), rep(0, 50))
    offset <- stats::median((lfc - theta)[1:40])
    padj <- stats::p.adjust(2 * stats::pt(-abs((lfc - offset) / lc$se), lc$df), "BH")
    sp <- c(rep("human", 40), rep("ecoli", 20))
    expect_equal(cen$offset[cen$class == "human"], offset)
    expect_equal(cen$n_called_centred[cen$class == "human"], sum(padj[sp == "human"] < 0.05))
    expect_equal(cen$n_called_centred[cen$class == "ecoli"], sum(padj[sp == "ecoli"] < 0.05))
    expect_equal(cen$n_in_family[cen$class == "human"], 40L)
    # a table that the refit does not reproduce: the count is not computed and the check says so; no fallback
    s2 <- mk435_set(species = TRUE)
    k435_limma_cell(s2, perturb = TRUE)
    r2 <- k435_run(s2, c("aggregate", "FALSE", "FALSE"))
    cen2 <- utils::read.delim(file.path(r2$out, "feature-agg-toy-prot_lfq-centred.tsv"))
    expect_true(all(grepl("^not computed: moderated check failed", cen2$status)))
    expect_true(all(is.na(cen2$n_called_centred)))
    chk2 <- utils::read.delim(file.path(r2$out, "feature-export-moderated-check.tsv"), colClasses = "character")
    expect_match(chk2$status, "^not computed: moderated check failed")
})

test_that("KIT-435 diagnostic: the moderated check writes per-class readings for each eBayes setting, and a table made with other settings than the app's defaults fails the check and is reproduced by its own setting only", {
    expect_true(is.function(get0("scModeratedDiagRows")))
    skip_if(!is.function(get0("scModeratedDiagRows")))
    skip_if(!requireNamespace("limma", quietly = TRUE))
    s <- mk435_set(species = TRUE)
    k435_limma_cell(s, ebayes = c(FALSE, FALSE))      # a run whose eBayes settings were changed from the installed ones
    r <- k435_run(s, c("aggregate", "FALSE", "FALSE"))
    # the check refits with the installed settings (trend and robust TRUE): it fails on this table
    chk <- utils::read.delim(file.path(r$out, "feature-export-moderated-check.tsv"), colClasses = "character")
    expect_match(chk$status, "^not computed: moderated check failed")
    dg <- utils::read.delim(file.path(r$out, "feature-export-moderated-diag.tsv"), colClasses = c(ebayes = "character", class = "character"))
    expect_true(all(c("run", "assay", "contrast", "ebayes", "class", "n", "rel_p_median", "rel_p_p95", "max_abs_lfc_dev", "n_within", "share_within",
                      "n_p_above", "rel_p_median_p_above", "rel_p_p95_p_above", "max_abs_lfc_dev_p_above", "n_within_p_above", "share_within_p_above") %in% names(dg)))
    expect_setequal(unique(dg$ebayes), c("trend=FALSE,robust=FALSE", "trend=FALSE,robust=TRUE", "trend=TRUE,robust=FALSE", "trend=TRUE,robust=TRUE"))
    expect_equal(nrow(dg), 12L)
    expect_setequal(unique(dg$class), c("all", "human", "ecoli"))
    ff <- dg[dg$ebayes == "trend=FALSE,robust=FALSE", ]
    expect_equal(ff$n[ff$class == "all"], 60L)
    expect_equal(ff$n[ff$class == "human"], 40L)
    expect_equal(ff$n[ff$class == "ecoli"], 20L)
    expect_true(all(ff$share_within == 1))
    expect_true(all(ff$max_abs_lfc_dev < 1e-9))
    expect_true(all(ff$rel_p_p95 < 1e-6))
    tt <- dg[dg$ebayes == "trend=TRUE,robust=TRUE", ]
    expect_true(all(tt$share_within < 1))
    expect_true(all(tt$max_abs_lfc_dev < 1e-9))                   # the fold change does not depend on the moderation
    expect_true(all(tt$rel_p_p95 > 1e-6))
    expect_true(all(dg$n_p_above <= dg$n))
    # counts and quantiles only: no feature key or id
    expect_false(grepl("F00[0-9][0-9]", paste(readLines(file.path(r$out, "feature-export-moderated-diag.tsv")), collapse = "\n")))
})

test_that("KIT-435 settings of the refit: recorded TRUE/TRUE, recorded FALSE/FALSE, and absent from a readable record (the installed defaults, said in the check row); an unreadable record refuses", {
    expect_true(is.function(get0("scRecordedEbayes")))
    skip_if(!is.function(get0("scRecordedEbayes")))
    skip_if(!requireNamespace("limma", quietly = TRUE))
    chk_of <- function(table_made_with, recorded) {
        s <- mk435_set(species = TRUE)
        k435_limma_cell(s, ebayes = table_made_with, recorded = recorded)
        r <- k435_run(s, c("aggregate", "FALSE", "FALSE"))
        list(chk = utils::read.delim(file.path(r$out, "feature-export-moderated-check.tsv"), colClasses = "character"),
             cen = utils::read.delim(file.path(r$out, "feature-agg-toy-prot_lfq-centred.tsv")))
    }
    # recorded TRUE/TRUE: the refit uses them
    a <- chk_of(c(TRUE, TRUE), c(TRUE, TRUE))
    expect_identical(a$chk$status, "computed")
    expect_identical(c(a$chk$ebayes_trend, a$chk$ebayes_robust, a$chk$ebayes_source), c("TRUE", "TRUE", "record"))
    # recorded FALSE/FALSE: the refit follows the record, so a table made that way is reproduced
    b <- chk_of(c(FALSE, FALSE), c(FALSE, FALSE))
    expect_identical(b$chk$status, "computed")
    expect_identical(c(b$chk$ebayes_trend, b$chk$ebayes_robust, b$chk$ebayes_source), c("FALSE", "FALSE", "record"))
    expect_true(all(is.finite(b$cen$n_called_centred[b$cen$class != "not_scored"])))
    # recorded FALSE/FALSE but the table was made with TRUE/TRUE: the check refuses
    d <- chk_of(c(TRUE, TRUE), c(FALSE, FALSE))
    expect_match(d$chk$status, "^not computed: moderated check failed")
    expect_true(all(is.na(d$cen$n_called_centred)))
    # a readable record with no eBayes entry: the installed defaults TRUE/TRUE, and the row says so
    e <- chk_of(c(TRUE, TRUE), "absent")
    expect_identical(e$chk$status, "computed")
    expect_identical(c(e$chk$ebayes_trend, e$chk$ebayes_robust), c("TRUE", "TRUE"))
    expect_match(e$chk$ebayes_source, "installed default")
    # no readable record: the settings are not recorded, and nothing is guessed
    f <- chk_of(c(TRUE, TRUE), NULL)
    expect_identical(f$chk$status, "not computed: settings not recorded")
    expect_true(all(is.na(f$cen$n_called_centred)))
    expect_match(f$cen$status[[1L]], "^not computed: settings not recorded")
})
