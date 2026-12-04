# KIT-317 scorer re-cut, known-answer tests SC-1 to SC-7 and the carried-cell identity against the KIT-295 scorer (1e223c96b).
# Synthetic fixtures only; no real data. Needs K295_ROOT (the package root, full git history), jsonlite and digest.
root <- Sys.getenv("K295_ROOT")
if (!nzchar(root)) root <- "."
sc_dir <- file.path(root, "docs/qa/workflow-execution/kit/kit-295/scorer")
source(file.path(sc_dir, "scorer-lib.R"))
source(file.path(sc_dir, "scorer-cell.R"))
source(file.path(sc_dir, "scorer-set.R"))
BASE_SCORER_COMMIT <- "1e223c96b0a29f632454d5d6ed1febdd68cbc20c"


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


dfa <- function(p, lfc = rep(1, length(p)), called = rep(FALSE, length(p)), ids = paste0("f", seq_along(p))) {
    data.frame(key = ids, feature_id = ids, assay = "a", contrast = "c", log2fc = lfc, p = p, called = called, stringsAsFactors = FALSE)
}
sub_da <- function(keep, lfc = NULL, called = NULL) {
    d <- toy_da()
    d <- d[d$feature_id %in% keep, , drop = FALSE]
    if (!is.null(lfc)) d$log2fc[match(names(lfc), d$feature_id)] <- lfc
    if (!is.null(called)) d$called_own[match(names(called), d$feature_id)] <- called
    d
}
score_supplied <- function(da, controls, truth_tab = truth, truths = NULL, extra = list()) {
    f <- mk_cell(tempfile("k317sc"), "sup", da = da, option = "supplied_controls")
    pl <- utils::modifyList(plan0, c(list(option = "supplied_controls", supplied_controls = controls), extra))
    if (!is.null(truths)) pl$truths <- truths
    scScoreCell(f$rec, f$cell, pl, samples, truth = truth_tab)
}
no_val553 <- function(m, measure) !any(m$measure == measure & m$status == SC_VAL553_STATUS & is.finite(m$value))

test_that("SC-1 the reading constant is the one switch and holds the owner's answer (VAL-586: reading a)", {
    expect_identical(SC_SUPPLIED_NULL_READING, "a")
})

test_that("SC-1 case 1: every truth null is a control -> not computable (VAL-553); no wrong-sign-only FDP; family labels", {
    ctl <- IDS[11:60]
    # one wrong-sign call among the 10 non-controls (F0005 is a positive, expected +1, called down)
    da <- sub_da(IDS[1:10], lfc = c(F0005 = -1), called = c(F0005 = TRUE))
    m <- score_supplied(da, ctl)
    for (meas in c("truth_fdp", "truth_null_call_rate", "truth_n_null_calls", "truth_n_false_calls")) {
        r <- m[m$measure == meas & m$detail == "truth", ]
        expect_identical(r$status, SC_VAL553_STATUS, info = meas)
        expect_true(is.na(r$value), info = meas)
    }
    expect_false(any(m$measure == "truth_fdp" & m$status == "computed"))
    expect_identical(st(m, "true_null_share", "share of the tested features that are truth nulls", contrast = "B-A"), SC_VAL553_STATUS)
    expect_identical(st(m, "truth_bias", "truth uncentred null", contrast = "B-A"), SC_VAL553_STATUS)
    expect_identical(st(m, "truth_rmse", "truth uncentred null", contrast = "B-A"), SC_VAL553_STATUS)
    expect_equal(val(m, "truth_n_null_tested", "truth", contrast = "B-A"), 0)
    expect_equal(val(m, "truth_n_null_truth", "truth", contrast = "B-A"), 50)
    # the positive-class measures stay computed, with the family labels (F3)
    expect_identical(st(m, "truth_tpr", "truth", contrast = "B-A"), "computed")
    expect_equal(val(m, "truth_tpr", "truth", contrast = "B-A"), 4 / 10)
    expect_equal(val(m, "truth_family_size", "truth", contrast = "B-A"), 10)
    expect_equal(val(m, "truth_family_positive_share", "truth", contrast = "B-A"), 1)
    lab <- m$detail[m$measure == "truth_family_label"]
    expect_match(lab, "test family = non-control features (size 10, positive share 1); not comparable with options that test the controls", fixed = TRUE)
    expect_match(m$detail[m$measure == "calls_family_label"], "not comparable with options that test the controls", fixed = TRUE)
    # the recall-at-precision rows (truth ids k160, k161) read the same status
    m2 <- score_supplied(da, ctl, truths = list(list(id = "k160", mode = "standard", frame_rule = "uncentred", complete_null = TRUE)))
    r <- m2[m2$measure == "truth_recall_at_precision", ]
    expect_true(nrow(r) == 2L && all(r$status == SC_VAL553_STATUS) && all(is.na(r$value)))
})

test_that("SC-1 case 2 (p15-like): nulls partly controls -> computed on the human nulls and labelled; the E. coli frame reads its status", {
    tr <- data.frame(key = IDS, class = c(rep("changed", 10), rep("null", 50)), expected = c(rep(1, 10), rep(0, 50)),
                     truth_status = "scored", reason = NA_character_, species = c(rep("yeast", 10), rep("ecoli", 20), rep("human", 30)),
                     stringsAsFactors = FALSE)
    ctl <- IDS[11:30]   # the E. coli nulls
    da <- sub_da(c(IDS[1:10], IDS[31:60]), called = c(F0035 = TRUE))   # one human null called
    m <- score_supplied(da, ctl, tr, truths = list(list(id = "truth", mode = "standard", frame_rule = "ecoli", complete_null = FALSE)))
    expect_identical(st(m, "truth_fdp", "truth", contrast = "B-A"), "computed")
    expect_equal(val(m, "truth_fdp", "truth", contrast = "B-A"), 1 / 5)
    expect_equal(val(m, "truth_n_null_tested", "truth", contrast = "B-A"), 30)
    expect_equal(val(m, "truth_n_null_truth", "truth", contrast = "B-A"), 50)
    lab <- m$detail[m$measure == "null_class_label"]
    expect_length(lab, 1L)
    expect_match(lab, "nulls = human only", fixed = TRUE)
    expect_identical(m$status[m$measure == "frame_offset"], "not computed: no E. coli key tested")
    expect_equal(val(m, "truth_family_size", "truth", contrast = "B-A"), 40)
    expect_equal(val(m, "truth_family_positive_share", "truth", contrast = "B-A"), 10 / 40)
})

test_that("SC-1 case 3: a few truth nulls outside the control list -> no status written; computed with n_null_tested and a label", {
    ctl <- IDS[11:57]   # three nulls (F0058 to F0060) are not in the list
    da <- sub_da(c(IDS[1:10], IDS[58:60]), called = c(F0058 = TRUE))
    m <- score_supplied(da, ctl)
    expect_true(no_val553(m, "truth_fdp"))
    expect_false(any(m$status == SC_VAL553_STATUS))
    expect_equal(val(m, "truth_n_null_tested", "truth", contrast = "B-A"), 3)
    expect_equal(val(m, "truth_n_null_truth", "truth", contrast = "B-A"), 50)
    lab <- m$detail[m$measure == "null_class_label"]
    expect_length(lab, 1L)
    expect_match(lab, "the 3 truth nulls outside the control list; the other 47 are controls, untested", fixed = TRUE)
    expect_equal(val(m, "truth_fdp", "truth", contrast = "B-A"), 1 / 5)    # computed, but only ever beside the label and n_null_tested
    expect_equal(val(m, "truth_n_null_calls", "truth", contrast = "B-A"), 1)
})

test_that("SC-1 per truth set: scSuppliedNullClass classes", {
    k <- function(ctl, tab = truth) scSuppliedNullClass(tab, ctl)$kind
    expect_identical(k(IDS[11:60]), "all_controls")
    expect_identical(k(IDS[11:20]), "partly_controls")
    expect_identical(k(character()), "no_controls_among_nulls")
    expect_identical(k(IDS[1:10]), "no_controls_among_nulls")   # the list holds positives only
    expect_identical(k(IDS, truth[truth$class == "changed", ]), "no_null_class")
    # a truth set whose nulls are not the list (qPCR-like: no null class) is not keyed
    qp <- data.frame(key = IDS, class = "other", expected = 0.3, truth_status = "scored", reason = NA, stringsAsFactors = FALSE)
    expect_identical(k(IDS[11:60], qp), "no_null_class")
})

test_that("a plan without a supplied list writes no SC-1 row (the cell is unchanged)", {
    f <- mk_cell(tempfile("k317sc"), "c0")
    m <- scScoreCell(f$rec, f$cell, plan0, samples, truth = truth)
    expect_false(any(m$measure %in% c("truth_n_null_tested", "truth_family_size", "truth_family_label", "calls_family_label", "null_class_label")))
    expect_false(any(m$status == SC_VAL553_STATUS))
})

test_that("SC-4 null fold-change error summary: known percentiles and counts above 0.5 and 1.0 log2", {
    e <- (1:50) / 40
    s <- scNullErrorSummary(e)
    expect_equal(s$median, 25.5 / 40)
    expect_equal(s$p95, (47 + 0.55) / 40)          # type 7: h = 49 * 0.95 + 1 = 47.55
    expect_equal(s$p99, (49 + 0.51) / 40)          # h = 49 * 0.99 + 1 = 49.51
    expect_equal(c(s$exceed[["0.5"]]$count, s$exceed[["1"]]$count), c(30, 10))
    expect_equal(c(s$exceed[["0.5"]]$share, s$exceed[["1"]]$share), c(0.6, 0.2))
    expect_equal(SC_NULL_ERROR_BOUNDS, c(0.5, 1.0))
    expect_match(scNullErrorSummary(numeric())$status, "^not computed")
    # through the cell: the nulls F0011 to F0060 carry errors i/40 (truth expected 0), only when the plan asks
    da <- toy_da()
    da$log2fc[11:60] <- (1:50) / 40
    f <- mk_cell(tempfile("k317sc"), "ne", da = da)
    m <- scScoreCell(f$rec, f$cell, utils::modifyList(plan0, list(null_error_summary = TRUE)), samples, truth = truth)
    d <- "truth uncentred null"
    expect_equal(val(m, "null_abs_error_median", d, contrast = "B-A"), 25.5 / 40)
    expect_equal(val(m, "null_abs_error_p95", d, contrast = "B-A"), (47 + 0.55) / 40)
    expect_equal(val(m, "null_abs_error_exceed_count", paste(d, "> 0.5"), contrast = "B-A"), 30)
    expect_equal(val(m, "null_abs_error_exceed_share", paste(d, "> 1"), contrast = "B-A"), 0.2)
    m0 <- scScoreCell(f$rec, f$cell, plan0, samples, truth = truth)
    expect_false(any(grepl("^null_abs_error|^null_error", m0$measure)))
})

test_that("SC-6 the secondary frame centres on the tested keys of the named species (species:human)", {
    tr <- data.frame(key = IDS, class = c(rep("changed", 10), rep("null", 50)), expected = c(rep(1, 10), rep(0, 50)),
                     truth_status = "scored", reason = NA_character_, species = c(rep("yeast", 10), rep("ecoli", 20), rep("human", 30)),
                     stringsAsFactors = FALSE)
    da <- toy_da()
    da$log2fc[11:60] <- 0.3     # every null is shifted by +0.3
    ac <- scTruthAccuracy(scNormaliseDa(da), tr, frame_rule = "species:human")
    fo <- ac$frame_offsets
    expect_identical(fo$frame, c("uncentred", "human_centred"))
    expect_equal(fo$offset[[2]], 0.3)
    en <- ac$error[ac$error$class == "null", ]
    expect_equal(en$bias[en$frame == "uncentred"], 0.3)
    expect_equal(en$bias[en$frame == "human_centred"], 0, tolerance = 1e-12)
    expect_equal(ac$null_abs_error[["human_centred"]], rep(0, 50), tolerance = 1e-12)
    ac2 <- scTruthAccuracy(scNormaliseDa(da), tr[tr$species != "human", ], frame_rule = "species:human")
    expect_identical(ac2$frame_offsets$status[[2]], "not computed: no human key tested")
})

test_that("SC-2 pairing is within (option, design, variant): three designs never pair across", {
    u <- paste0("u", 1:4)
    plan <- data.frame(run = paste0(rep(c("A", "B", "BD"), each = 4), u), unit = rep(u, 3), option = "none", pair_group = "g",
                       design = rep(c("A", "B", "BD"), each = 4), variant = "", pair_shared_file = "", split_pair = "", stringsAsFactors = FALSE)
    set.seed(1)
    das <- stats::setNames(lapply(plan$run, function(r) dfa(rep(0.1, 6), stats::rnorm(6))), plan$run)
    pt <- scPairTable(plan, das)
    expect_equal(nrow(pt$pairs), 3 * 6)          # not C(12, 2) = 66
    expect_identical(sort(unique(pt$pairs$design)), c("A", "B", "BD"))
    expect_true(all(table(pt$pairs$design) == 6L))
    # no pair joins two runs of the same unit in different designs: every pair holds two different units
    expect_true(all(pt$pairs$unit_a != pt$pairs$unit_b))
    expect_equal(nrow(pt$summary), 3 * 2 * 3)    # three designs x two readings x three measures, keyed by design
    expect_true(all(pt$summary$n_pairs[pt$summary$reading == "all pairs"] == 6))
    expect_null(pt$split_summary)
    # a plan with no design or variant writes the 0.9.1 columns
    p1 <- plan[plan$design == "A", ]; p1$design <- ""
    pt1 <- scPairTable(p1, das)
    expect_false("design" %in% names(pt1$pairs))
    expect_equal(nrow(pt1$pairs), 6L)
})

test_that("SC-3 tl4_h: concordance over the ten split pairs per option, contrast and design; min to max and type-7 percentiles", {
    ids <- paste0("f", 1:6)
    set.seed(7)
    mk <- function(sfx, des) {
        do.call(rbind, lapply(1:10, function(i) {
            data.frame(run = sprintf("%s-H%02d%s", des, i, sfx), unit = sprintf("H%02d%s", i, sfx), option = "o", pair_group = "tl4_h",
                       design = des, variant = "", split_pair = sprintf("H%02d", i), pair_shared_file = "", stringsAsFactors = FALSE)
        }))
    }
    plan <- rbind(mk("a", "A"), mk("b", "A"), mk("a", "BD"), mk("b", "BD"))
    base <- stats::rnorm(6)
    lfc <- stats::setNames(lapply(plan$run, function(r) base + stats::rnorm(6, sd = if (startsWith(r, "A-")) 0.3 else 1)), plan$run)
    das <- stats::setNames(lapply(plan$run, function(r) dfa(rep(0.1, 6), lfc[[r]], ids = ids)), plan$run)
    pt <- scPairTable(plan, das)
    expect_equal(nrow(pt$pairs), 2 * 190 / 1 * 1)    # all pairs of 20 half-units, within each design (not 780 across)
    for (des in c("A", "BD")) {
        pr <- vapply(1:10, function(i) stats::cor(lfc[[sprintf("%s-H%02da", des, i)]], lfc[[sprintf("%s-H%02db", des, i)]]), 0)
        s <- pt$split_summary[pt$split_summary$design == des & pt$split_summary$measure == "pearson", ]
        expect_equal(nrow(s), 1L)
        expect_equal(s$n_pairs, 10)
        expect_equal(c(s$min, s$max), range(pr), tolerance = 1e-12)
        expect_equal(c(s$lower, s$upper), unname(stats::quantile(pr, c(0.025, 0.975), type = 7)), tolerance = 1e-12)
        expect_equal(s$median, stats::median(pr), tolerance = 1e-12)
    }
    # without split_pair the file is not produced
    p2 <- plan; p2$split_pair <- ""
    expect_null(scPairTable(p2, das)$split_summary)
})

test_that("SC-5 and SC-7 batch_in_model: pre-RUV matrix, the after side not computed, the batch in the model", {
    smp <- cbind(samples, batch = as.character(b8))
    pre <- rows60(y8)
    # the cell's matrix.tsv removes the group effect, to show the cell reads the pre-RUV matrix for the test and representation
    mat <- rows60(2 * (b8 == 2) + rep(c(1, -1), 4L))
    f <- mk_cell(tempfile("k317sc"), "bim", pre = pre, mat = mat, option = "batch_in_model")
    pl <- utils::modifyList(plan0, list(option = "batch_in_model", option_class = "batch_in_model", nuisance_cols = "batch",
                                         nuisance_types = "categorical", batch_main = "batch", batch_in_model = TRUE))
    m <- scScoreCell(f$rec, f$cell, pl, smp, truth = truth)
    nc <- "not computed: batch held in the model"
    expect_identical(st(m, "pca_status"), nc)
    expect_identical(st(m, "rle", "option"), nc)
    expect_identical(st(m, "pvca", "option"), nc)
    expect_identical(st(m, "silhouette_group", "option"), nc)
    expect_identical(st(m, "lisi_batch", "option"), nc)
    expect_identical(st(m, "separation", "option"), nc)
    expect_false(any(m$measure %in% c("D_w", "S", "ratio_S") & m$detail == "option"))
    expect_false(any(grepl("^ratio_", m$measure)))
    expect_true(is.finite(val(m, "D_w", "baseline")))
    expect_true(is.finite(val(m, "rle_abs_median", "baseline")))
    # the test model reads the pre-RUV values: the group partial R2 of the option equals the baseline's, not the corrected matrix's
    expect_true(is.finite(val(m, "partial_r2_group", "option")))
    expect_equal(val(m, "partial_r2_group", "option"), val(m, "partial_r2_group", "baseline"), tolerance = 1e-12)
    expect_true(any(m$measure == "partial_r2_nuisance_in_model" & grepl("declared batch (batch) is in the model", m$detail, fixed = TRUE)))
    # groups_all_features_batch: runner class w_in_model with the flag: W path as before, plus the in-the-model label
    wv <- as.numeric(b8 == 2)
    g <- mk_cell(tempfile("k317sc"), "gab", pre = pre, mat = mat, w = wv, ruv_record = list(k_proteomics = list(best_k = "1")),
                 option = "groups_all_features_batch")
    pl2 <- utils::modifyList(pl, list(option = "groups_all_features_batch", option_class = "w_in_model"))
    m2 <- scScoreCell(g$rec, g$cell, pl2, smp, truth = truth)
    expect_true(any(m2$measure == "partial_r2_nuisance_in_model"))
    expect_true(any(grepl("^sensitivity", m2$detail[m2$measure == "D_w"])))
    expect_false(any(m2$status == nc))
    # a carried class has no label; an unknown class is still refused
    f3 <- mk_cell(tempfile("k317sc"), "n")
    m3 <- scScoreCell(f3$rec, f3$cell, plan0, samples, truth = truth)
    expect_false(any(m3$measure == "partial_r2_nuisance_in_model"))
    expect_error(scScoreCell(f$rec, f$cell, utils::modifyList(pl, list(option_class = "nope")), smp), "unknown option class")
    expect_true("batch_in_model" %in% SC_OPTION_CLASSES)
})

test_that("carried identity: a synthetic carried cell set scores byte-identically with this scorer and the 0.9.1 scorer", {
    base_env <- new.env(parent = globalenv())
    for (f in c("scorer-lib.R", "scorer-cell.R", "scorer-set.R")) {
        txt <- suppressWarnings(system2("git", c("-C", shQuote(normalizePath(root)), "show", shQuote(paste0(BASE_SCORER_COMMIT, ":docs/qa/workflow-execution/kit/kit-295/scorer/", f))), stdout = TRUE, stderr = TRUE))
        if (!is.null(attr(txt, "status"))) stop("git show failed: ", paste(utils::head(txt, 3), collapse = " "))
        eval(parse(text = txt), base_env)
    }
    s <- mk_set()
    s$plan$pair_group <- c("g", "", "g")
    s$plan$bootstrap <- "TRUE"
    out_new <- file.path(s$base, "out-new")
    out_old <- file.path(s$base, "out-old")
    scScoreRuns(s$plan, s$records, s$cells, out_new)
    base_env$scScoreRuns(s$plan, s$records, s$cells, out_old)
    fn <- sort(list.files(out_new))
    expect_identical(fn, sort(list.files(out_old)))
    expect_true(length(fn) >= 9L)
    for (f in fn) {
        a <- readBin(file.path(out_new, f), "raw", 1e7)
        b <- readBin(file.path(out_old, f), "raw", 1e7)
        expect_identical(a, b, info = f)
    }
    expect_true(file.exists(file.path(out_new, "pair-concordance.tsv")))
    expect_false(file.exists(file.path(out_new, "pair-split-summary.tsv")))
})
