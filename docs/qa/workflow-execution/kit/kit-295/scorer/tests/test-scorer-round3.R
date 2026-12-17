# KIT-295 scorer, round 3 (Declaration read 3, part 1): R3-01, 02, 03, 05, 06, 07 and the scorer side of 11. Pure known answers.
root <- Sys.getenv("K295_ROOT")
if (!nzchar(root)) root <- "."
sc_dir <- file.path(root, "docs/qa/workflow-execution/kit/kit-295/scorer")
source(file.path(sc_dir, "scorer-lib.R"))
source(file.path(sc_dir, "scorer-cell.R"))
source(file.path(sc_dir, "scorer-set.R"))

test_that("R3-01: an assay that removed factors keeps its k when another assay is refused", {
    rr <- list(assay_without_factors = TRUE, k_omics = list(k = "3", factors = list(pos = list(k = "3"))))
    r <- scKFromRecord(list(ruv_record = rr), c("pos", "neg"), "groups_all_features")
    expect_equal(r$k, c(pos = 3, neg = 0))
    expect_identical(r$notes[["neg"]], "refused assay: kept without RUV, scored with k = 0")
    expect_identical(r$notes[["pos"]], "")
    both <- scKFromRecord(list(ruv_record = list(assay_without_factors = TRUE)), c("pos", "neg"), "groups_all_features")
    expect_equal(both$k, c(pos = 0, neg = 0))
    ruv <- data.frame(assay = c("pos", "neg"), k = c(2L, 4L), stringsAsFactors = FALSE)
    fb <- scKFromRecord(list(ruv_record = list()), c("pos", "neg"), "groups_all_features", ruv)
    expect_equal(fb$k, c(pos = 2, neg = 4))
})

test_that("R3-02: N1 and N2 (and designs A and B) of one level are never pooled", {
    mk <- function(variant, vals, design = "") do.call(rbind, lapply(seq_along(vals), function(i) data.frame(
        run = paste0(variant, design, i), set = "s", unit = paste0("u", i), level = "L", variant = variant, design = design,
        option = "o", measure = "S", assay = "a", contrast = "", detail = "option", value = vals[[i]], status = "computed",
        stringsAsFactors = FALSE)))
    m <- rbind(mk("N1", 1:10), mk("N2", 101:110))
    s <- scUnitSummary(m, NULL)
    expect_equal(nrow(s), 2L)
    expect_equal(sort(s$median), c(5.5, 105.5))
    expect_equal(s$n_units, c(10, 10))
    md <- rbind(mk("", 1:10, "A"), mk("", 11:20, "B"))
    expect_equal(sort(scUnitSummary(md, NULL)$median), c(5.5, 15.5))
    plan <- data.frame(run = c("a1", "a2", "b1", "b2"), level = "L", variant = c("N1", "N1", "N2", "N2"), design = "", option = "o",
                       stringsAsFactors = FALSE)
    dfa <- function(p) data.frame(key = "f", feature_id = paste0("f", seq_along(p)), assay = "a", contrast = "c", log2fc = 1, p = p,
                                  called = FALSE, stringsAsFactors = FALSE)
    das <- list(a1 = dfa(c(0.1, 0.3, 0.5, 0.7, 0.9)), a2 = dfa(c(0.2, 0.4, 0.6, 0.8, 1)), b1 = dfa(rep(0.5, 5)), b2 = dfa(rep(0.5, 5)))
    k <- scKsLevel(plan, das)
    expect_equal(nrow(k), 2L)
    expect_equal(k$ks_mean_ecdf[k$variant == "N1"], 0.1, tolerance = 1e-12)
    expect_equal(k$ks_mean_ecdf[k$variant == "N2"], 0.5, tolerance = 1e-12)
})

test_that("R3-03: declared levels of every multi-unit set; the plan reader fills a blank level", {
    ids <- c("lipid_s0-u3", "lipid_s3-u1", "lipid_full", "tl4_c0", "tl4_c2-u4", "tl4_h", "seqc-site2", "quartet_pairs-D5",
             "quartet_batch-b04", "schurch_n6-d7", "cox", "p15", "tmt", "quartet_bal", "schurch_full", "tl4_a15")
    expect_identical(scDeclaredLevel(ids), c("lipid_s0", "lipid_s3", "lipid_full", "tl4_c0", "tl4_c2", "tl4_h", "seqc", "quartet_pairs",
                                             "quartet_batch", "schurch_n6", "", "", "", "", "", ""))
    base <- data.frame(run = c("a", "b", "c"), set = c("seqc", "tl4_h", "cox"), unit = c("seqc-s1", "tl4_h-1", "cox"), option = "none",
                       route = "x", option_class = "none", baseline_run = c("a", "b", "c"), design_file = "d", primary = "A,B",
                       key_adapter = "identity", stringsAsFactors = FALSE)
    expect_identical(scReadPlan(base)$level, c("seqc", "tl4_h", ""))
    given <- base
    given$level <- c("mine", "", "")
    expect_identical(scReadPlan(given)$level[1:2], c("mine", "tl4_h"))
})

g8 <- rep(c("A", "B"), each = 4L)
b8 <- c(1, 1, 2, 2, 1, 1, 2, 2)
side <- rep(c("L", "H"), 4L)
y8 <- 3 * (g8 == "B") + 2 * (b8 == 2) + rep(c(1, -1), 4L)
Y8 <- matrix(rep(y8, each = 60L), nrow = 60L)
colnames(Y8) <- paste0("s", 1:8)

test_that("R3-05: one partial R^2 per declared reading, joint where no readings are declared", {
    nu <- data.frame(batch = b8, side = side)
    joint <- scPartialR2(Y8, g8, nu)
    expect_equal(joint$q, 2)
    one <- scPartialR2(Y8, g8, nu["batch"])
    expect_equal(one$q, 1)
    expect_equal(one$df_resid, 5)
    expect_equal(one$nuisance_median, 0.5, tolerance = 1e-10)
    two <- scPartialR2(Y8, g8, nu["side"])
    expect_equal(two$q, 1)
    expect_equal(two$df_resid, 5)
    # through the cell scorer: two readings, the first plain, the second labelled
    base <- tempfile("k295r3")
    cell <- file.path(base, "cells", "r")
    rec <- file.path(base, "records", "r")
    dir.create(cell, recursive = TRUE)
    dir.create(rec, recursive = TRUE)
    ids <- sprintf("F%04d", 1:60)
    mm <- cbind(data.frame(feature_id = ids, assay = "all"), as.data.frame(Y8))
    wt <- function(x, p) utils::write.table(x, p, sep = "\t", quote = FALSE, row.names = FALSE)
    wt(mm, file.path(cell, "matrix_pre_ruv.tsv"))
    wt(mm, file.path(cell, "matrix.tsv"))
    wt(data.frame(feature_id = ids, assay = "all", contrast = "B-A", log2fc = 1, p = 0.5, s_own = 0.9, call_statistic = "q",
                  called_own = FALSE, mean_expression = 1), file.path(cell, "da.tsv"))
    jsonlite::write_json(list(run = "r", outcome = "completed", seconds = 1, samples_retained = 8L, ruv_record = list()),
                         file.path(rec, "record.json"), auto_unbox = TRUE, null = "null")
    des <- data.frame(sample = paste0("s", 1:8), group = g8, batch = b8, side = side, stringsAsFactors = FALSE)
    pl <- list(option = "none", option_class = "none", primary = c("A", "B"), key_adapter = "identity", nuisance_cols = c("batch", "side"),
               nuisance_types = c("categorical", "categorical"), batch_main = "batch", nuisance_readings = list("batch", "side"), truths = list())
    m <- scScoreCell(rec, cell, pl, des)
    q <- m[m$measure == "partial_r2_q" & m$detail %in% c("option", "option [side]"), ]
    expect_equal(q$value[q$detail == "option"], 1)
    expect_equal(q$value[q$detail == "option [side]"], 1)
    expect_equal(m$value[m$measure == "partial_r2_nuisance" & m$detail == "option"], 0.5, tolerance = 1e-10)
    pl$nuisance_readings <- NULL
    mj <- scScoreCell(rec, cell, pl, des)
    expect_equal(mj$value[mj$measure == "partial_r2_q" & mj$detail == "option"], 2)
    expect_error(scReadPlan(data.frame(run = "r", set = "s", unit = "u", option = "none", route = "x", option_class = "none",
                                       baseline_run = "r", design_file = "d", primary = "A,B", key_adapter = "identity",
                                       nuisance_cols = "batch", nuisance_readings = "batch;side", stringsAsFactors = FALSE)),
                 "nuisance_readings must name nuisance columns")
})

test_that("R3-06: one batch in a unit is no nuisance factor, not aliased and not an error", {
    one <- scPartialR2(Y8, g8, nuisance = rep("b1", 8))
    expect_identical(one$nuisance_status, "no nuisance factor within a unit (one batch)")
    expect_identical(one$status, "computed")
    expect_identical(scBatchEligibility(g8, rep("b1", 8)), "no nuisance factor within a unit (one batch)")
    expect_identical(scPartialR2(Y8, g8, nuisance = g8)$nuisance_status, "aliased with the group: not computable")
})

test_that("R3-07: replicate groups from the sheet, and the technical-replicate agreement on them", {
    d <- data.frame(sample = c("tl4_b01_d5_1", "tl4_b01_d5_2", "tl4_b01_d5_3", "tl4_b02_d6_1", "tl4_b02_d6_2", "tl4_b02_d6_3"),
                    batch = c("b01", "b01", "b01", "b02", "b02", "b02"), material = c("d5", "d5", "d5", "d6", "d6", "d6"),
                    stringsAsFactors = FALSE)
    expect_equal(scReplicateGroups(d, "batch,material"), c(rep("b01_d5", 3), rep("b02_d6", 3)))
    expect_equal(scReplicateGroups(d, "regex:^tl4_(b[0-9]+)_([a-z0-9]+)_[0-9]+$"), c(rep("b01_d5", 3), rep("b02_d6", 3)))
    set.seed(2)
    X <- matrix(stats::rnorm(60 * 6), 60L)
    colnames(X) <- d$sample
    tr <- scTechRep(X, scReplicateGroups(d, "batch,material"))
    expect_identical(tr$status, "computed")
    expect_equal(tr$n_groups, 2L)
})

test_that("R3-11 (scorer side): contrast orientation, the flip, the refusal and the primary check", {
    gr <- c("E", "C", "H1E-B", "H1E-C")
    expect_equal(scContrastOrientation("E-C", "E-C", gr), 1L)
    expect_equal(scContrastOrientation("C-E", "E-C", gr), -1L)
    expect_equal(scContrastOrientation("H1E-B-H1E-C", "H1E-C-H1E-B", gr), -1L)
    expect_true(is.na(scContrastOrientation("E-Z", "E-C", gr)))
    expect_identical(scCheckPrimary("E-C", c("E", "C"), gr), "ok")
    expect_identical(scCheckPrimary("C-E", c("E", "C"), gr), "fail: primary contrast reversed")
    expect_identical(scCheckPrimary("H1E-B-E", c("E", "C"), gr), "fail: not the declared primary")
    # through the cell scorer: the app says A-B, the truth contrast is B-A; a positive (theta +1) the app calls +1 is a true call only after the flip
    base <- tempfile("k295r3")
    cell <- file.path(base, "cells", "r")
    rec <- file.path(base, "records", "r")
    dir.create(cell, recursive = TRUE)
    dir.create(rec, recursive = TRUE)
    ids <- sprintf("F%04d", 1:60)
    mm <- cbind(data.frame(feature_id = ids, assay = "all"), as.data.frame(Y8))
    wt <- function(x, p) utils::write.table(x, p, sep = "\t", quote = FALSE, row.names = FALSE)
    wt(mm, file.path(cell, "matrix_pre_ruv.tsv"))
    wt(mm, file.path(cell, "matrix.tsv"))
    wt(data.frame(feature_id = ids, assay = "all", contrast = "A-B", log2fc = c(rep(-1, 5), rep(0, 55)), p = c(rep(0.001, 5), rep(0.5, 55)),
                  s_own = 0.01, call_statistic = "q", called_own = c(rep(TRUE, 5), rep(FALSE, 55)), mean_expression = 1),
       file.path(cell, "da.tsv"))
    jsonlite::write_json(list(run = "r", outcome = "completed", seconds = 1, samples_retained = 8L, ruv_record = list()),
                         file.path(rec, "record.json"), auto_unbox = TRUE, null = "null")
    des <- data.frame(sample = paste0("s", 1:8), group = g8, stringsAsFactors = FALSE)
    truth <- data.frame(key = ids, class = c(rep("changed", 5), rep("null", 55)), expected = c(rep(1, 5), rep(0, 55)),
                        truth_status = "scored", reason = NA, stringsAsFactors = FALSE)
    pl <- list(option = "none", option_class = "none", primary = c("A", "B"), key_adapter = "identity",
               contrast_map = c("A-B" = "B-A"), truths = list(list(id = "t", mode = "standard", frame_rule = "uncentred", complete_null = TRUE)))
    m <- scScoreCell(rec, cell, pl, des, truth = list(t = list("B-A" = truth)))
    expect_equal(m$value[m$measure == "contrast_orientation"], -1)
    expect_equal(m$value[m$measure == "truth_n_true_calls"], 5)
    expect_equal(m$value[m$measure == "truth_fdp"], 0)
    # an unknown orientation refuses the truth rows
    pl$contrast_map <- c("A-B" = "X-Y")
    m2 <- scScoreCell(rec, cell, pl, des, truth = list(t = list("X-Y" = truth)))
    expect_match(m2$status[m2$measure == "truth"], "^not computed: contrast orientation unknown")
    expect_false(any(m2$measure == "truth_fdp"))
})
