# KIT-448: the Figure 4 measures referenced to the unchanged class (design revision 2, R2.1 to R2.4). Synthetic fixtures with hand-computed values only; no real data.
# Fail-first: every test asks for the functions of KIT-448 by name, so on the earlier scorer (9aeaae9f4) each one fails on "is.function".
root <- Sys.getenv("K295_ROOT")
if (!nzchar(root)) root <- "."
sc_dir <- file.path(root, "docs/qa/workflow-execution/kit/kit-295/scorer")
source(file.path(sc_dir, "scorer-lib.R"))
source(file.path(sc_dir, "scorer-cell.R"))
source(file.path(sc_dir, "scorer-set.R"))

needs <- function(...) {
    fs <- c(...)
    for (nm in fs) expect_true(is.function(get0(nm)), info = paste("missing function", nm))
    skip_if(!all(vapply(fs, function(nm) is.function(get0(nm)), NA)))
}
# the synthetic cell, set and limma helpers of test-scorer-cell.R: its top-level assignments only (its tests are not run here)
for (e in parse(file.path(sc_dir, "tests", "test-scorer-cell.R"))) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, envir = environment())

test_that("M1 interval: the order-statistic interval of a median, with the sizes and coverages of R2.2", {
    needs("scRefInterval")
    ix <- function(n) { r <- scRefInterval(seq_len(n) * 1.0); c(r$lo, r$hi, round(r$coverage, 3)) }
    expect_equal(ix(16L), c(4, 13, 0.979))
    expect_equal(ix(17L), c(5, 13, 0.951))
    expect_equal(ix(18L), c(5, 14, 0.969))
    expect_equal(ix(202L)[1:2], c(87, 116))
    expect_equal(ix(3500L)[1:2], c(1692, 1809))
    r <- scRefInterval(c(5, 1, 3, 2, 4, NA, Inf))           # non-finite values are dropped; five values have no 95 % interval
    expect_equal(r$n, 5L); expect_equal(r$median, 3)
    expect_match(r$status, "^not computed: too few")
    expect_equal(scRefInterval(numeric())$n, 0L)
})

test_that("M4: the directional area is the Mann-Whitney probability with ties half, and a common shift does not move it", {
    needs("scRefAuc")
    expect_equal(scRefAuc(c(3, 4), c(1, 2, 3)), 5.5 / 6)
    expect_equal(scRefAuc(c(3, 4) + 7, c(1, 2, 3) + 7), 5.5 / 6)
    expect_equal(scRefAuc(c(-3, -4) * -1, c(1, 2, 3)), 5.5 / 6)
    expect_true(is.na(scRefAuc(numeric(), 1:3)))
})

test_that("M5: the call at a reference point is the Benjamini-Hochberg call of t = (b - point) / se over the family, and the shift of every b by a constant moves the point with it", {
    needs("scRefCall")
    b <- c(1, 0, 0.01); se <- rep(0.1, 3); df <- rep(20, 3)
    expect_equal(scRefCall(b, se, df, 0)$called, c(TRUE, FALSE, FALSE))
    expect_equal(scRefCall(b, se, df, 0.5)$called, c(TRUE, TRUE, TRUE))
    p <- 2 * stats::pt(-abs((b - 0.2) / se), df)
    expect_equal(scRefCall(b, se, df, 0.2)$padj, stats::p.adjust(p, "BH"))
    expect_equal(scRefCall(b + 3, se, df, 3.2)$padj, scRefCall(b, se, df, 0.2)$padj)       # F5
    r <- scRefCall(c(1, NA, 0.5), c(0.1, 0.1, 0), c(5, 5, 5), 0)                            # no standard error: out of the family
    expect_equal(r$use, c(TRUE, FALSE, FALSE))
})

test_that("M6: the precision-recall curve of a ranking, the recall at a precision, the grid and the paper's class sizes, on a hand case", {
    needs(c("scRefPrCurve", "scRefPrAt", "scRefPrGrid"))
    rows <- data.frame(p = c(0.05, 0.01, 0.04, 0.02, 0.03), tie = 1, key = letters[1:5], changed = c(FALSE, TRUE, TRUE, TRUE, FALSE), stringsAsFactors = FALSE)
    cv <- scRefPrCurve(rows, n_changed = 3, n_human = 2)
    # order by p: b(T), d(T), e(F), c(T), a(F)
    expect_equal(cv$recall, c(1, 2, 2, 3, 3) / 3)
    expect_equal(cv$precision, c(1, 1, 2 / 3, 3 / 4, 3 / 5))
    expect_equal(scRefPrAt(cv, 0.95)$recall, 2 / 3); expect_equal(scRefPrAt(cv, 0.95)$n_called, 2)
    expect_equal(scRefPrAt(cv, 0.75)$recall, 1); expect_equal(scRefPrAt(cv, 0.75)$n_called, 4)
    expect_identical(scRefPrAt(cv, 1.01)$status, "not reached")
    expect_equal(cv$precision_paper[[4L]], 1 * 1556 / (1 * 1556 + 0.5 * 3453))              # recall 1, one of two unchanged features called
    g <- scRefPrGrid(cv, c(0, 0.5, 0.9, 1))
    expect_equal(g, c(1, 1, 0.75, 0.75))
    expect_true(is.na(scRefPrGrid(cv[0, ], 0.5)))
    # a miss (a changed feature never ranked) lowers the recall, not the precision
    cv2 <- scRefPrCurve(rows, n_changed = 4, n_human = 2)
    expect_equal(max(cv2$recall), 0.75)
    # the ranking of a first feature that is false never reaches a target
    r0 <- rows; r0$p[r0$key == "a"] <- 0.001
    expect_identical(scRefPrAt(scRefPrCurve(r0, 3, 2), 0.95)$status, "not reached")        # precision 0, 1/2, 2/3, 1/2, 3/5
})

# ---- one cell: a fixture of 20 unchanged and two changed groups -------------------------------------------------------------------------------------------------------------
ref_fixture <- function(shift = 0, set = "toy", df = 10, se = 0.1) {
    ub <- seq(-0.6, -0.4, length.out = 20L) + shift
    g1 <- c(0.4, 0.45, 0.5, 0.5, 0.55, 0.6) + shift
    g2 <- c(-1.4, -1.5, -1.5, -1.6) + shift
    b <- c(ub, g1, g2)
    n <- length(b)
    key <- sprintf("K%02d", seq_len(n))
    sp <- c(rep("human", 20L), rep("ecoli", 6L), rep("yeast", 4L))
    tr <- data.frame(key = key, class = c(rep("null", 20L), rep("changed", 10L)), expected = c(rep(0, 20L), rep(1, 6L), rep(-1, 4L)), truth_status = "scored",
                     reason = NA_character_, species = sp, stringsAsFactors = FALSE)
    p <- 2 * stats::pt(-abs(b / se), df)
    # the application's own table tests against 0 (the shift is in its estimates)
    d <- data.frame(key = key, feature_id = key, assay = "all", contrast = "B-A", log2fc = b, p = p, called = stats::p.adjust(p, "BH") < 0.05, adj_p = stats::p.adjust(p, "BH"),
                    stringsAsFactors = FALSE)
    fs <- list(status = "ok", source = "store_fit", mod = data.frame(feature_id = key, coef = "1|store_fit|B-A", estimate = b, se = se, t = b / se, df_total = df, t_fit = b / se,
                                                                      stringsAsFactors = FALSE))
    list(d = d, tr = tr, fs = fs, meta = list(run = "r1", set = set, unit = "u1", route = "prot_lfq", option = "none", variant = "N1", design = "A"))
}
ref_run <- function(fx, fs = fx$fs, paper = NULL, paper_n = SC_REF_PAPER_N) scRefCell(fx$d, fx$d, fx$tr, fx$meta, "all", "B-A", "truth", fs, paper, paper_n)
mrow <- function(r, rule = "class_median", kind, class = "all") r$measures[r$measures$rule == rule & r$measures$class_kind == kind & r$measures$class == class, , drop = FALSE]
crow <- function(r, point, kind, class, rule = NULL) {
    x <- r$calls[r$calls$point == point & r$calls$class_kind == kind & r$calls$class == class, , drop = FALSE]
    if (!is.null(rule)) x <- x[x$rule == rule, , drop = FALSE]
    x
}

test_that("M1 to M4 of a fixture: the offset, the spread, the ratio recovered relative to the unchanged class and as tested, and the separation", {
    needs("scRefCell")
    r <- ref_run(ref_fixture(set = "toy"))
    u <- mrow(r, kind = "unchanged")
    expect_equal(u$n, 20L); expect_equal(u$centre, -0.5); expect_equal(u$mean, -0.5)
    expect_equal(u$m2_about_centre, stats::median(abs(seq(-0.6, -0.4, length.out = 20L) + 0.5)))
    expect_equal(u$m2_about_zero, stats::median(abs(seq(-0.6, -0.4, length.out = 20L))))
    expect_equal(c(u$int_lo, u$int_hi), c(sort(seq(-0.6, -0.4, length.out = 20L))[6L], sort(seq(-0.6, -0.4, length.out = 20L))[15L]))   # qbinom(0.025, 20, 1/2) = 6
    g <- mrow(r, kind = "changed", class = "changed")
    expect_equal(nrow(g), 1L)
    r2 <- ref_run(ref_fixture(set = "seqc"))
    g1 <- mrow(r2, kind = "changed", class = "1"); g2 <- mrow(r2, kind = "changed", class = "-1")
    expect_equal(g1$class_median, 0.5); expect_equal(g1$expected, 1)
    expect_equal(g1$m3_err_ref, 0.5 - (-0.5) - 1); expect_equal(g1$m3_share_ref, 1)         # recovered in full relative to the unchanged class
    expect_equal(g1$m3_err_zero, -0.5); expect_equal(g1$m3_share_zero, 0.5)                  # as tested: half
    expect_equal(g2$class_median, -1.5); expect_equal(g2$m3_err_ref, -1.5 + 0.5 + 1); expect_equal(g2$m3_share_ref, 1)
    expect_equal(g1$m4_auc, 1); expect_equal(g2$m4_auc, 1)
    # the all-controls row of SEQC is a sensitivity centre: the unweighted median of b - theta over every scored control
    a <- mrow(r2, rule = "all_ercc_median", kind = "unchanged")
    th <- c(rep(0, 20), rep(1, 6), rep(-1, 4))
    expect_equal(a$centre, stats::median(c(seq(-0.6, -0.4, length.out = 20L), c(0.4, 0.45, 0.5, 0.5, 0.55, 0.6), c(-1.4, -1.5, -1.5, -1.6)) - th))
})

test_that("F5: adding a constant to every estimate moves M1 by the constant and changes no other referenced measure (M2, M3, M4, M5 at the centre)", {
    needs("scRefCell")
    a <- ref_run(ref_fixture(0, "seqc")); k <- 0.3; b <- ref_run(ref_fixture(k, "seqc"))
    ua <- mrow(a, kind = "unchanged"); ub <- mrow(b, kind = "unchanged")
    expect_equal(ub$centre, ua$centre + k)
    expect_equal(ub$m2_about_centre, ua$m2_about_centre)
    for (cl in c("1", "-1")) {
        x <- mrow(a, kind = "changed", class = cl); y <- mrow(b, kind = "changed", class = cl)
        expect_equal(y$m3_err_ref, x$m3_err_ref); expect_equal(y$m3_share_ref, x$m3_share_ref); expect_equal(y$m4_auc, x$m4_auc)
    }
    ca <- ref_run(ref_fixture(0, "toy")); cb <- ref_run(ref_fixture(k, "toy"))
    for (cls in list(c("unchanged", "unchanged"), c("changed", "changed"))) {
        x <- crow(ca, "c", cls[[1L]], cls[[2L]]); y <- crow(cb, "c", cls[[1L]], cls[[2L]])
        expect_equal(y[, c("n_tested", "n_in_family", "n_called", "n_above", "n_below")], x[, c("n_tested", "n_in_family", "n_called", "n_above", "n_below")])
    }
})

test_that("M5 of a fixture: the unchanged class is called against 0 and not against its own median; F3 holds at 0 and fails when the application's adjusted p differs", {
    needs("scRefCell")
    fx <- ref_fixture(set = "toy")
    r <- ref_run(fx)
    z <- crow(r, "zero", "unchanged", "unchanged"); cc <- crow(r, "c", "unchanged", "unchanged")
    expect_equal(z$n_called, 20L)                         # |b| of 0.4 to 0.6 at se 0.1: all called against 0
    expect_equal(cc$n_called, 0L)                         # against the class median none is
    expect_equal(crow(r, "c", "changed", "changed")$n_called_expected + crow(r, "c", "changed", "changed")$n_called_wrong, crow(r, "c", "changed", "changed")$n_called)
    all0 <- crow(r, "zero", "all", "all")
    expect_equal(all0$f3_max_rel, 0, tolerance = 1e-12); expect_equal(all0$f3_call_diff, 0L)
    expect_equal(all0$n_in_family, all0$f7_tested)
    # the scorer's own definitions: calls on scored features, null calls false, a wrong-sign call on a changed feature false
    expect_equal(all0$n_calls, sum(fx$d$called)); expect_equal(all0$n_false, 20L); expect_equal(all0$fdp, 20 / 30)
    expect_equal(crow(r, "c_lo", "unchanged", "unchanged")$point_value, scRefInterval(seq(-0.6, -0.4, length.out = 20L))$lo)
    chk <- scRefChecks(r$calls, NULL)
    expect_true(all(chk$pass[chk$check %in% c("capture_status", "F2_p_rel_dev", "F2_lfc_dev", "F3_adj_p_rel", "F3_calls", "F7_family")]))
    bad <- fx; bad$d$adj_p <- bad$d$adj_p * 1.1
    chk2 <- scRefChecks(ref_run(bad)$calls, NULL)
    expect_false(chk2$pass[chk2$check == "F3_adj_p_rel"])
    # a table with rows of NA p in the middle and at the end (p15 DIA: 4,834 rows, 4,668 tested): the calls are those of the table without them and F3 holds
    na <- function(k) data.frame(key = paste0("NA", k), feature_id = paste0("NA", k), assay = "all", contrast = "B-A", log2fc = NA_real_, p = NA_real_, called = FALSE, adj_p = NA_real_, stringsAsFactors = FALSE)
    fn <- fx; fn$d <- rbind(fx$d[1:10, ], na(1:2), fx$d[11:30, ], na(3:5))
    rn <- ref_run(fn); zn <- crow(rn, "zero", "all", "all"); z0 <- crow(ref_run(fx), "zero", "all", "all")
    expect_equal(zn$f3_call_diff, 0L); expect_equal(zn$f3_key_diff, 0L); expect_equal(zn$n_tested, z0$n_tested); expect_equal(zn$n_called, z0$n_called)
    expect_equal(zn$f3_both + zn$f3_app_only + zn$f3_mine_only + zn$f3_neither, zn$n_tested)
    expect_equal(crow(rn, "zero", "unchanged", "unchanged")$n_called, crow(ref_run(fx), "zero", "unchanged", "unchanged")$n_called)
    expect_true(all(scRefChecks(rn$calls, NULL)$pass))
    # the F3 diagnosis (counts only): the cross-tab, the key-joined count and the disagreeing features, on a fixture whose application calls differ at three features
    expect_equal(all0$f3_both + all0$f3_app_only + all0$f3_mine_only + all0$f3_neither, all0$n_tested)
    expect_equal(c(all0$f3_app_only, all0$f3_mine_only, all0$f3_key_diff, all0$f3_dup_keys), c(0L, 0L, 0L, 0L))
    flip <- fx; i <- c(1L, 2L, 25L); flip$d$called[i] <- !flip$d$called[i]
    fz <- crow(ref_run(flip), "zero", "all", "all")
    expect_equal(fz$f3_call_diff, 3L); expect_equal(fz$f3_app_only + fz$f3_mine_only, 3L); expect_equal(fz$f3_key_diff, 3L)
    expect_equal(fz$f3_app_calls, sum(flip$d$called)); expect_true(fz$f3_dis_app_adj_le05 <= 3L); expect_true(fz$f3_dis_lfc_ge025 <= 3L)
    expect_true(all(is.na(crow(ref_run(flip), "c", "all", "all")$f3_both)))      # the cross-tab is the zero point's only
    expect_equal(sum(crow(ref_run(flip), "zero", "unchanged", "unchanged")$f3_both, crow(ref_run(flip), "zero", "unchanged", "unchanged")$f3_app_only,
                     crow(ref_run(flip), "zero", "unchanged", "unchanged")$f3_mine_only, crow(ref_run(flip), "zero", "unchanged", "unchanged")$f3_neither), 20L)
})

test_that("F2 and the outcomes of the capture: a fit that reproduces the p is used; a wrong df is a valid 'not computed'; no capture file is an instrument failure; a fit with no df is valid", {
    needs(c("scReadFitStats", "scRefMatchFit"))
    fx <- ref_fixture()
    ok <- scRefMatchFit(fx$d, fx$fs)
    expect_identical(ok$match$status, "computed"); expect_identical(ok$class, "computed"); expect_lt(ok$match$max_rel_dev, 1e-9); expect_equal(ok$t_dev, 0)
    wrong <- fx$fs; wrong$mod$df_total <- 3
    w <- scRefMatchFit(fx$d, wrong)
    expect_match(w$match$status, "^not computed: moderated check failed"); expect_identical(w$class, "f2_failed")
    ab <- scRefMatchFit(fx$d, list(status = "absent")); expect_identical(ab$class, "capture_absent"); expect_match(ab$match$status, "instrument failure")
    nd <- scRefMatchFit(fx$d, list(status = "no_df")); expect_identical(nd$class, "no_df"); expect_match(nd$match$status, "no degrees of freedom")
    # the cell then gives M1 to M4 and a row per point with the status, no counts
    r <- ref_run(fx, list(status = "absent"))
    expect_true(nrow(r$measures) > 0L)
    expect_true(all(grepl("instrument failure", r$calls$status))); expect_true(all(is.na(r$calls$n_called)))
    # the files: ids are those of the application, remapped to the table's through da-app.tsv
    cell <- tempfile("fs"); dir.create(cell)
    expect_identical(scReadFitStats(cell)$status, "absent")
    fsf <- data.frame(feature_id = c("a", "b", "c"), assay = "all", contrast = "B-A", coef = "1|store_fit|B-A", est = c(1, 2, 3), se = 0.5, df = 8, t_fit = c(2, 4, 6),
                      t_table = NA_real_, source = "store_fit", status = "ok", stringsAsFactors = FALSE)
    utils::write.table(fsf, file.path(cell, "fit-stats.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    x <- scReadFitStats(cell)
    expect_identical(x$status, "ok"); expect_identical(x$mod$feature_id, c("a", "b", "c")); expect_equal(x$mod$t, c(2, 4, 6))
    utils::write.table(data.frame(feature_id = c("a", "b", "c"), assay = "all", log2FC = 1), file.path(cell, "da-app.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    utils::write.table(data.frame(feature_id = c("X:a", "X:b", "X:c"), assay = "all", log2FC = 1), file.path(cell, "da.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    expect_identical(scReadFitStats(cell)$mod$feature_id, c("X:a", "X:b", "X:c"))
    fsf$df <- NA_real_
    utils::write.table(fsf, file.path(cell, "fit-stats.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    expect_identical(scReadFitStats(cell)$status, "no_df")
    # the capture's own account (K448D-16): a wrong source or model, a missing fit or a failed capture is an instrument failure even when a fit file exists; the lifecycle
    # switch is labelled; a capture on the declared source with no df stays the valid "not computed"
    cap <- function(st) utils::write.table(data.frame(run = "r", status = st, n_fits = 1, n_rows = 3, note = "", expected_source = "store_fit", source_read = "kernel_fit",
                                                     da_model = "limma", expected_model = "limma", stringsAsFactors = FALSE), file.path(cell, "fit-capture.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    fsf$df <- 8; utils::write.table(fsf, file.path(cell, "fit-stats.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    for (st in c("source_mismatch", "no_fit", "capture_error")) { cap(st); r <- scReadFitStats(cell); expect_identical(r$status, "absent"); expect_identical(r$note, st) }
    cap("test_switch_absent"); expect_identical(scReadFitStats(cell)$status, "switch")
    sw <- scRefMatchFit(ref_fixture()$d, scReadFitStats(cell)); expect_identical(sw$class, "switch"); expect_match(sw$match$status, "lifecycle switch")
    cap("ok"); expect_identical(scReadFitStats(cell)$status, "ok")
})

# ---- Cox: the 2 x 2, the key sets, the anchor ----------------------------------------------------------------------------------------------------------------------------
cox_fixture <- function() {
    set.seed(448)
    nh <- 60L; ne <- 20L
    b <- c(stats::rnorm(nh, -1.0, 0.15), stats::rnorm(ne, 0.9, 0.25), stats::rnorm(4L, 0, 0.1))       # human, E. coli, four features with no truth row
    b[1:2] <- c(-2.5, -2.4)                                                                           # two human features rank first against 0: precision stays below 0.95
    se <- rep(0.1, length(b)); df <- rep(8, length(b))
    key <- sprintf("C%03d", seq_along(b))
    tr <- data.frame(key = key[1:(nh + ne)], class = c(rep("null", nh), rep("changed", ne)), expected = c(rep(0, nh), rep(1.585, ne)), truth_status = "scored",
                     reason = NA_character_, species = c(rep("human", nh), rep("ecoli", ne)), stringsAsFactors = FALSE)
    tr <- rbind(tr, data.frame(key = c("C_untested1", "C_untested2", "C_untested3"), class = "changed", expected = 1.585, truth_status = "scored", reason = NA_character_,
                               species = "ecoli", stringsAsFactors = FALSE))      # truth keys with no tested feature: misses in the union view, whatever the paper's key set holds
    p <- 2 * stats::pt(-abs(b / se), df)
    d <- data.frame(key = key, feature_id = key, assay = "all", contrast = "H-L", log2fc = b, p = p, called = stats::p.adjust(p, "BH") < 0.05, adj_p = stats::p.adjust(p, "BH"),
                    stringsAsFactors = FALSE)
    fs <- list(status = "ok", source = "store_fit", mod = data.frame(feature_id = key, coef = "1|store_fit|H-L", estimate = b, se = se, t = b / se, df_total = df, t_fit = b / se, stringsAsFactors = FALSE))
    list(d = d, tr = tr, fs = fs, meta = list(run = "cox-full_none", set = "cox", unit = "cox-full", route = "prot_lfq", option = "none", variant = "N1", design = "A"), key = key)
}

test_that("M6: the 2 x 2 on the key sets, cell A on KS-rec is the scorer's own recall at precision (the anchor), and the aggregates hold no feature key", {
    needs("scRefPrRows")
    fx <- cox_fixture()
    paper <- data.frame(key = c(fx$key[1:50], fx$key[61:75], "C_untested1", "C_untested2"), species = c(rep("human", 50), rep("ecoli", 15), "ecoli", "ecoli"), stringsAsFactors = FALSE)
    fit_n <- c(ecoli = 17, human = 50)      # the fixture's own counts stand in for the paper's 1,556 and 3,453
    r <- ref_run(fx, paper = paper, paper_n = fit_n)
    pr <- r$pr
    expect_setequal(unique(pr$key_set), c("KS-rec", "KS-union", "KS-paper"))
    expect_setequal(unique(pr$cell), c("A", "B", "C", "D"))
    rec_rows <- data.frame(key = fx$key[1:80], p = fx$d$p[1:80], log2fc = fx$d$log2fc[1:80], changed = c(rep(FALSE, 60), rep(TRUE, 20)), stringsAsFactors = FALSE)
    for (tg in c(0.98, 0.95)) {
        old <- scRecallAtPrecision(rec_rows, tg)
        a <- pr[pr$key_set == "KS-rec" & pr$cell == "A" & pr$size_basis == "observed" & pr$target == tg, ]
        expect_identical(a$status, if (identical(old$status, "not reached")) "not reached" else "computed")
        expect_equal(a$recall, old$recall); expect_equal(a$n_called, old$n_called)
        expect_equal(a$anchor_ok, identical(old$status, "not reached"))
    }
    # signed against c ranks E. coli features first and reaches a precision the two-sided ranking against 0 does not
    d95 <- function(cell, ks = "KS-rec", basis = "observed") pr[pr$key_set == ks & pr$cell == cell & pr$size_basis == basis & pr$target == 0.95, ]
    expect_identical(d95("A")$status, "not reached")
    expect_identical(d95("D")$status, "computed"); expect_gt(d95("D")$recall, 0.5)
    # the union view counts every scored truth key of the changed class with no tested feature as a miss, from the truth file alone (three here; the paper keys name two of them)
    expect_equal(d95("D", "KS-union")$n_changed, 23); expect_equal(d95("D", "KS-rec")$n_changed, 20)
    expect_equal(d95("D", "KS-paper")$n_changed, 17); expect_equal(d95("D", "KS-paper")$n_unchanged, 50)
    expect_equal(nrow(r$curve), 3 * 4 * 101)
    # no feature key in any output
    for (x in list(r$measures, r$calls, r$pr, r$curve)) expect_false(any(c("key", "feature_key", "feature_id") %in% names(x)) || any(grepl("^C[0-9]{3}$", unlist(x))))
    # without the paper key set, its rows say so and the 2 x 2 stands on the other two
    r0 <- ref_run(fx, paper = NULL)
    expect_equal(r0$pr$n_changed[r0$pr$key_set == "KS-union"][[1L]], 23)      # KS-union does not depend on the paper key set
    # a paper key set outside KIT-161's 2 % group counts is "not computed", and the other two sets stand
    r2 <- ref_run(fx, paper = paper)
    expect_true(any(r2$pr$key_set == "KS-paper" & grepl("^not computed: paper key set not reproduced \\(50 human, 17 E. coli against 3453 and 1556\\)", r2$pr$status)))
    expect_false(any(r2$pr$key_set == "KS-paper" & !is.na(r2$pr$recall)))
    expect_true(all(!is.na(r2$pr$recall[r2$pr$key_set == "KS-rec" & r2$pr$status == "computed"])))
    expect_true(any(r0$pr$key_set == "KS-paper" & grepl("^not computed: paper key set not built", r0$pr$status)))
    expect_false(any(r0$pr$key_set == "KS-paper" & !is.na(r0$pr$recall)))
    # the Cox anchor of F4 is data specific: on the fixture it fails and says so
    chk <- scRefChecks(r$calls, r$pr)
    expect_false(chk$pass[chk$check == "F4_cox_anchor"])
    expect_true(all(chk$pass[grepl("^F9_anchor", chk$check)]))
})

# ---- the score job: files, the flag, no change without the flag ---------------------------------------------------------------------------------------------------------
fix_da <- function(cell) {
    da <- scReadTsv(file.path(cell, "da.tsv"))                       # the application's adjusted p is the Benjamini-Hochberg value of its raw p (F3)
    da$s_own <- stats::p.adjust(da$p, "BH"); da$called_own <- da$s_own < 0.05
    wtsv(da, file.path(cell, "da.tsv"))
}
put_fit_stats <- function(cell, lc, n = 60L) {
    fix_da(cell)
    f <- data.frame(feature_id = IDS, assay = "all", contrast = "B-A", coef = "1|store_fit|B - A", est = lc$da$log2fc, se = lc$se, df = lc$df, t_fit = lc$da$log2fc / lc$se,
                    t_table = NA_real_, source = "store_fit", status = "ok", stringsAsFactors = FALSE)
    utils::write.table(f, file.path(cell, "fit-stats.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
}
test_that("the score job writes the referenced files for the flagged cells when K448_REF is set, and not otherwise (the other outputs are byte for byte the same)", {
    needs("scWriteRefExport")
    skip_if(!requireNamespace("limma", quietly = TRUE))
    sha_all <- function(out) { f <- sort(list.files(out, full.names = TRUE)); stats::setNames(vapply(f, digest::digest, "", file = TRUE, algo = "sha256"), basename(f)) }
    s <- mk435_set(species = TRUE); lc <- k435_limma_cell(s); fix_da(file.path(s$cells, "base"))
    old <- Sys.getenv("K448_REF", unset = NA); on.exit(if (is.na(old)) Sys.unsetenv("K448_REF") else Sys.setenv(K448_REF = old), add = TRUE)
    Sys.unsetenv("K448_REF")
    r0 <- k435_run(s, c("TRUE", "FALSE", "FALSE"))
    expect_false(any(grepl("^ref-", list.files(r0$out))))
    h0 <- sha_all(r0$out)
    Sys.setenv(K448_REF = "1")
    s1 <- mk435_set(species = TRUE); lc1 <- k435_limma_cell(s1); put_fit_stats(file.path(s1$cells, "base"), lc1)
    r1 <- k435_run(s1, c("TRUE", "FALSE", "FALSE"))
    h1 <- sha_all(r1$out)
    expect_identical(h1[setdiff(names(h1), grep("^ref-", names(h1), value = TRUE))], h0)       # nothing earlier changes
    expect_true(all(c("ref-measures.tsv", "ref-calls.tsv", "ref-checks.tsv") %in% names(h1)))
    skip_if(!all(c("ref-measures.tsv", "ref-calls.tsv", "ref-checks.tsv") %in% names(h1)))
    m <- utils::read.delim(file.path(r1$out, "ref-measures.tsv"), colClasses = c(run = "character"))
    u <- m[m$rule == "class_median" & m$class_kind == "unchanged", ]
    expect_equal(u$n, 50L)
    expect_equal(u$centre, stats::median(lc1$da$log2fc[11:60]))                                       # the null truth features are 11 to 60
    ck <- utils::read.delim(file.path(r1$out, "ref-checks.tsv"))
    expect_true(all(ck$pass), info = paste(ck$check[!ck$pass], collapse = ","))
    cl <- utils::read.delim(file.path(r1$out, "ref-calls.tsv"))
    expect_equal(cl$n_in_family[cl$point == "zero" & cl$class_kind == "all"], 60L)
    # no capture file: the cell's other outputs are the same and the calls say instrument failure
    s2 <- mk435_set(species = TRUE); k435_limma_cell(s2); fix_da(file.path(s2$cells, "base"))
    r2 <- k435_run(s2, c("TRUE", "FALSE", "FALSE"))
    h2 <- sha_all(r2$out)
    expect_identical(h2[setdiff(names(h2), c("ref-calls.tsv", "ref-checks.tsv"))], h1[setdiff(names(h1), c("ref-calls.tsv", "ref-checks.tsv"))])
    expect_true(all(grepl("instrument failure", utils::read.delim(file.path(r2$out, "ref-calls.tsv"))$status)))
    # SEQC (trx_screen): no referenced calls (D3), M1 to M4 only
    s3 <- mk435_set(species = TRUE); k435_limma_cell(s3)
    s3$plan$route <- "trx_screen"
    r3 <- k435_run(s3, c("TRUE", "FALSE", "FALSE"))
    expect_true(file.exists(file.path(r3$out, "ref-measures.tsv"))); expect_false(file.exists(file.path(r3$out, "ref-calls.tsv")))
})

test_that("M7: the pooled false discovery proportion sums the false and the total calls over the contrasts", {
    needs("scRefPooled")
    calls <- data.frame(run = "r", set = "tmt", unit = "u", route = "prot_tmt", option = "none", variant = "N1", design = "A", assay = "all", truth_id = "t",
                        contrast = c("a", "b", "c"), point = "zero", rule = "zero", class_kind = "all", n_calls = c(10, 100, 0), n_false = c(1, 1, 0), stringsAsFactors = FALSE)
    p <- scRefPooled(calls)
    expect_equal(p$n_calls, 110); expect_equal(p$n_false, 2); expect_equal(p$pooled_fdp, 2 / 110); expect_equal(p$n_contrasts, 3L)
})
