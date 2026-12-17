# Lifecycle rerun 3 (run 50171549717): both val-run invocations were refused `val_spec_invalid` after the cells ran.
# The declaration gave e8a, e8c, e8b and chk the run-level method `clopper_pearson`, which the harness's valLevelInterval
# accepts only for per-unit values 0 or 1; KIT-167's per-unit values are rates and counts. This test runs the harness's own
# run-level step (valRunLevel, phase lifecycle) on the declaration's metric specs with synthetic KIT-167 values.

declaredMetrics <- function(ids) {
    path <- file.path(k167Dir(), "evidence", "lifecycle", "declaration.json")
    if (!file.exists(path)) stop("no lifecycle declaration in this tree", call. = FALSE)
    decl <- msrval:::valReadDeclaration(path)
    decl$metrics <- Filter(function(m) m[["id"]] %in% ids, decl$metrics)
    decl
}

metricRows <- function(id, arm, units, values) {
    data.frame(truth_id = "primary", unit = units, metric = id, arm = arm, view = sprintf("intersection(%s)", arm),
               value = values, stringsAsFactors = FALSE)
}

runLevel <- function(decl, metrics, units) {
    tryCatch(msrval::valRunLevel(decl, metrics, data.frame(unit = units, unit_role = "independent"), phase = "lifecycle"),
             error = function(e) conditionMessage(e))
}

test_that("T-RL-1: the run-level step accepts the V8 metrics' per-unit rates over the 2 lifecycle units", {
    skip_if_not_installed("msrval")
    decl <- declaredMetrics(c("e8a", "e8c", "e8b"))
    expect_identical(vapply(decl$metrics, `[[`, "", "id"), c("e8a", "e8c", "e8b"))
    units <- c("UP000000750_s0_main", "UP000000750_s0_disjoint")
    metrics <- rbind(metricRows("e8a", "map", units, c(0.01, 0.02)), metricRows("e8c", "map", units, c(0.97, 0.95)),
                     metricRows("e8b", "map", units, c(0.03, 0.04)))
    res <- runLevel(decl, metrics, units)
    expect_false(is.character(res), info = if (is.character(res)) res else "")
    expect_identical(nrow(res), 3L)
    expect_true(all(res$blinded))
})

test_that("T-RL-2: a rate that is NA for one unit does not abort the run-level step", {
    skip_if_not_installed("msrval")
    decl <- declaredMetrics(c("e8a", "e8c", "e8b"))
    units <- c("UP000000750_s0_main", "UP000000750_s0_disjoint")
    metrics <- rbind(metricRows("e8a", "map", units, c(0.01, NA)), metricRows("e8c", "map", units, c(0.97, NA)),
                     metricRows("e8b", "map", units, c(0.03, NA)))
    res <- runLevel(decl, metrics, units)
    expect_false(is.character(res), info = if (is.character(res)) res else "")
})

test_that("T-RL-3: the run-level step accepts the check metric's counts over the 12 check units", {
    skip_if_not_installed("msrval")
    decl <- declaredMetrics("chk")
    units <- c("v1_UP000000750", "v2_shuffle_s0", "v2_reverse_s0", "v3_s0", "v4_s0", "v5_s0", "v6_hku419_t4", "v6_hku419_t1",
               "v6_hku419_tantan", "v9_s0", "v10_s0", "v7_s0")
    metrics <- metricRows("chk", "chk", units, c(0, 1574, 3, 0, 12, 7, 1574, 1574, 1500, 0, 44, 2))
    res <- runLevel(decl, metrics, units)
    expect_false(is.character(res), info = if (is.character(res)) res else "")
    expect_identical(nrow(res), 1L)
})
