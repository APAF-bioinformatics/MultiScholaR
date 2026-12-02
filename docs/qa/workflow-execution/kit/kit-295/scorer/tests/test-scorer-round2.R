# KIT-295 scorer, round 2: k from the record (SC-01), nuisance inputs (SC-08) and the set layer (SC-09), known answers.
root <- Sys.getenv("K295_ROOT")
if (!nzchar(root)) root <- "."
sc_dir <- file.path(root, "docs/qa/workflow-execution/kit/kit-295/scorer")
source(file.path(sc_dir, "scorer-lib.R"))
source(file.path(sc_dir, "scorer-cell.R"))
source(file.path(sc_dir, "scorer-set.R"))

test_that("SC-01: k per assay from the record", {
    kf <- function(rr, assays, option = "groups_all_features") scKFromRecord(list(ruv_record = rr), assays, option)
    expect_equal(kf(list(k_proteomics = list(best_k = "1")), "all")$k, c(all = 1))
    expect_equal(kf(list(k_trx = list(k = "3")), "all")$k, c(all = 3))
    expect_equal(kf(list(k_omics = list(k = "2,2")), c("pos", "neg"))$k, c(pos = 2, neg = 2))
    expect_equal(kf(list(k_omics = list(k = "2,3")), c("pos", "neg"))$k, c(pos = 2, neg = 3))
    e <- kf(list(k_omics = list(k = "3", factors = list(pos = list(k = "3")))), c("pos", "neg"))
    expect_equal(e$k, c(pos = 3, neg = 0))
    expect_identical(e$notes[["neg"]], "refused assay: kept without RUV, scored with k = 0")
    expect_identical(e$notes[["pos"]], "")
    f <- kf(list(assay_without_factors = TRUE), c("pos", "neg"))
    expect_equal(f$k, c(pos = 0, neg = 0))
    expect_true(all(f$notes == "refused assay: kept without RUV, scored with k = 0"))
    expect_equal(kf(list(k_proteomics = list(best_k = "2")), "all", "none")$k, c(all = 0))
    h <- kf(list(), "all")
    expect_true(is.na(h$k[["all"]]))
    expect_identical(h$notes[["all"]], "k not in the record")
    expect_equal(kf(list(k_proteomics = list(ruv_applied = "FALSE")), "all")$k, c(all = 0))
    # S_df with k not in the record: not computed, the m-PC values stay
    X <- rbind(c(0, 2, 10, 12), matrix(0, 49L, 4L))
    r <- scPcaSeparation(X, c("A", "A", "B", "B"), c("A", "B"), k = NA_real_)
    expect_identical(r$status, "computed")
    expect_identical(r$status_df, "not computed: k not in the record")
    expect_equal(r$D_w, sqrt(2), tolerance = 1e-8)
})

g8 <- rep(c("A", "B"), each = 4L)
b8 <- c(1, 1, 2, 2, 1, 1, 2, 2)
y8 <- 3 * (g8 == "B") + 2 * (b8 == 2) + rep(c(1, -1), 4L)
Y8 <- matrix(rep(y8, each = 60L), nrow = 60L)
colnames(Y8) <- paste0("s", 1:8)

test_that("SC-08: partial R^2 is gated by rank and degrees of freedom only; q is written; several nuisance columns", {
    one <- scPartialR2(Y8, g8, nuisance = paste0("s", 1:8))
    expect_identical(one$nuisance_status, "not computable: no residual degrees of freedom")
    expect_equal(one$df_resid, 0)
    r <- scPartialR2(Y8, g8, nuisance = b8)
    expect_equal(r$q, 1)
    two <- scPartialR2(Y8, g8, nuisance = data.frame(b = b8, r = 1:8))
    expect_equal(two$q, 2)
    expect_equal(two$df_resid, 4)
    expect_identical(two$nuisance_status, "computed")
    dup <- scPartialR2(Y8, g8, nuisance = data.frame(b = b8, b2 = b8))
    expect_equal(dup$q, 1)
    al <- scPartialR2(Y8, g8, nuisance = g8)
    expect_identical(al$nuisance_status, "aliased with the group: not computable")
    expect_equal(al$group_median, 18 / 34, tolerance = 1e-10)
    expect_equal(scRunRank(c(5, 3, 9, 1), c("A", "A", "B", "B")), c(2L, 1L, 2L, 1L))
    m1 <- scMatchSamples(c("S1", "S2"), c("s1", "s2"))
    expect_identical(m1$method, "lowercased")
    expect_equal(m1$at, c(1L, 2L))
    expect_equal(scMatchSamples(c("s1", "s2"), c("s2", "s1"))$at, c(2L, 1L))
    expect_identical(scMatchSamples(c("s1", "s2"), c("s2", "s1"))$method, "exact")
    expect_equal(scMatchSamples(c("s1", "s2"), c("s1", "s3"))$n_unmatched, 1L)
})

mrow <- function(run, level, option, value, measure = "S", unit = run) {
    data.frame(run = run, set = "s", unit = unit, level = level, option = option, measure = measure, assay = "a", contrast = "",
               detail = "option", value = value, status = "computed", stringsAsFactors = FALSE)
}
dfa <- function(p, lfc = rep(1, length(p)), called = rep(FALSE, length(p)), ids = paste0("f", seq_along(p))) {
    data.frame(key = ids, feature_id = ids, assay = "a", contrast = "c", log2fc = lfc, p = p, called = called, stringsAsFactors = FALSE)
}

test_that("SC-09: unit medians and intervals, KS over units", {
    m <- rbind(do.call(rbind, lapply(1:10, function(i) mrow(paste0("u", i), "L", "o", i))),
               do.call(rbind, lapply(1:4, function(i) mrow(paste0("v", i), "M", "o", c(4, 1, 3, 2)[[i]]))))
    s <- scUnitSummary(m, NULL)
    l <- s[s$level == "L", ]
    expect_equal(c(l$n_units, l$median, l$lower, l$upper), c(10, 5.5, 1.225, 9.775), tolerance = 1e-12)
    expect_identical(l$basis, "p2.5-p97.5")
    mm <- s[s$level == "M", ]
    expect_equal(c(mm$median, mm$lower, mm$upper), c(2.5, 1, 4))
    expect_identical(mm$basis, "min-max")
    plan <- data.frame(run = c("r1", "r2"), level = "L", option = "o", stringsAsFactors = FALSE)
    das <- list(r1 = dfa(c(0.1, 0.3, 0.5, 0.7, 0.9)), r2 = dfa(c(0.2, 0.4, 0.6, 0.8, 1)))
    k <- scKsLevel(plan, das)
    expect_equal(k$n_units, 2)
    expect_equal(k$ks_median_units, 0.15, tolerance = 1e-12)
    expect_equal(k$ks_mean_ecdf, 0.1, tolerance = 1e-12)
})

test_that("SC-09: agreement between the options of a unit", {
    plan <- data.frame(run = c("a", "b", "c"), set = "s", unit = "u", variant = "", design = "", option = c("x", "y", "z"),
                       stringsAsFactors = FALSE)
    base <- dfa(c(0.001, 0.001, 0.5, 0.5), c(1, -1, 0.1, 0.2), c(TRUE, TRUE, FALSE, FALSE))
    das <- list(a = base, b = base, c = dfa(c(0.001, 0.001, 0.5, 0.5), c(1, 1, 0.1, 0.2), c(TRUE, TRUE, FALSE, FALSE)))
    ag <- scAgreementTable(plan, das)
    expect_equal(nrow(ag), 3L)
    ab <- ag[ag$option_a == "x" & ag$option_b == "y", ]
    expect_equal(ab$jaccard, 1)
    expect_equal(ab$pearson, 1)
    ac <- ag[ag$option_a == "x" & ag$option_b == "z", ]
    expect_equal(ac$jaccard, 1 / 3)      # {f1+, f2-} against {f1+, f2+}: one shared of three
})

test_that("SC-09: cross-batch pairs, the shared-nothing reading, and subsample draws", {
    sf <- tempfile(fileext = ".tsv")
    writeLines(c("unit_a\tunit_b\tshares", "u1\tu2\tTRUE"), sf)
    plan <- data.frame(run = c("r1", "r2", "r3", "r4"), unit = c("u1", "u2", "u3", "u4"), option = "o", pair_group = c("g", "g", "g", "g"),
                       pair_shared_file = sf, stringsAsFactors = FALSE)
    das <- list(r1 = dfa(c(0.1, 0.1, 0.1, 0.1), c(1, 2, 3, 4)), r2 = dfa(c(0.1, 0.1, 0.1, 0.1), c(1, 2, 3, 4)),
                r3 = dfa(c(0.1, 0.1, 0.1, 0.1), c(4, 3, 2, 1)))
    pt <- scPairTable(plan, das)
    expect_equal(nrow(pt$pairs), 3L)
    all_p <- pt$summary[pt$summary$reading == "all pairs" & pt$summary$measure == "pearson", ]
    none_p <- pt$summary[pt$summary$reading == "pairs sharing nothing" & pt$summary$measure == "pearson", ]
    expect_equal(all_p$n_pairs, 3)
    expect_equal(none_p$n_pairs, 2)
    expect_equal(none_p$median, -1)
    expect_identical(pt$unpaired$run, "r4")
    # subsample: draws against the full design
    pl2 <- data.frame(run = c("d1", "d2", "d3", "d4"), option = "o", level = "L", full_run = c("F", "F", "F", "F2"), stringsAsFactors = FALSE)
    full <- dfa(c(0.001, 0.001, 0.001, 0.5), c(1, -1, 1, 0), c(TRUE, TRUE, TRUE, FALSE))
    d1 <- dfa(c(0.001, 0.5, 0.5, 0.5), c(1, 0, 0, 0), c(TRUE, FALSE, FALSE, FALSE))
    d2 <- dfa(c(0.001, 0.001, 0.001, 0.5), c(1, -1, 1, 0), c(TRUE, TRUE, TRUE, FALSE))
    d3 <- dfa(c(0.5, 0.5, 0.5, 0.5))
    ss <- scSubsampleTable(pl2, list(F = full, d1 = d1, d2 = d2, d3 = d3))
    x1 <- ss$draws[ss$draws$run == "d1", ]
    expect_equal(c(x1$jaccard, x1$precision, x1$recall), c(1 / 3, 1, 1 / 3), tolerance = 1e-12)
    x3 <- ss$draws[ss$draws$run == "d3", ]
    expect_equal(c(x3$jaccard, x3$recall), c(0, 0))
    expect_true(is.na(x3$precision))
    expect_identical(ss$unpaired$run, "d4")
    jj <- ss$summary[ss$summary$measure == "jaccard", ]
    expect_equal(c(jj$n_draws, jj$min, jj$max), c(3, 0, 1))
    expect_identical(jj$basis, "min-max")
})

test_that("SC-09: exemplar table from the plan", {
    pl <- data.frame(set = c("A", "A", "A", "B", "B", "C", "C", "C"), option = c("x", "y", "z", "x", "y", "x", "y", "z"),
                     band = "prot", n_samples = c(10, 10, 10, 20, 20, 20, 20, 20), exemplar_candidate = "TRUE",
                     stringsAsFactors = FALSE)
    e <- scExemplarTable(pl)
    expect_identical(e$exemplar, "C")
    expect_identical(e$rule, "full option list")
    expect_identical(e$full_option_list, "x,y,z")
})

test_that("SC-07: the plan reader validates and fills defaults", {
    base <- data.frame(run = "r", set = "s", unit = "u", option = "none", route = "x", option_class = "none", baseline_run = "r",
                       design_file = "d.tsv", primary = "A,B", key_adapter = "identity", stringsAsFactors = FALSE)
    p <- scReadPlan(base)
    expect_identical(p$treat_lfc, "0")
    expect_identical(p$truth_modes, "standard")
    expect_error(scReadPlan(base[, setdiff(names(base), "primary")]), "lacks the column")
    bad <- base
    bad$option_class <- "removed"
    expect_error(scReadPlan(bad), "unknown option_class")
    bad <- base
    bad$key_adapter <- "magic"
    expect_error(scReadPlan(bad), "unknown key_adapter")
    bad <- base
    bad$truth_modes <- "weird"
    expect_error(scReadPlan(bad), "unknown truth mode")
    bad <- base
    bad$baseline_run <- "other"
    expect_error(scReadPlan(bad), "baseline_run not in the plan")
    bad <- base
    bad$primary <- "A"
    expect_error(scReadPlan(bad), "primary must be two groups")
    row <- p
    row$controls_untested <- "TRUE"
    row$truth_ids <- "share,fold"
    row$truth_modes <- "standard,standard"
    row$truth_complete_null <- "TRUE,FALSE"
    pr <- scPlanRun(row)
    expect_true(pr$controls_untested)
    expect_equal(length(pr$truths), 2L)
    expect_identical(pr$truths[[2L]]$id, "fold")
    expect_true(pr$truths[[1L]]$complete_null)
    expect_false(pr$truths[[2L]]$complete_null)
})
