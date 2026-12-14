# KIT-403 (VAL-918, VAL-919, VAL-923, VAL-932): follow-up calibration of the MOFA2 leave-out support check on fresh seeds.
# Harness only: there is no change to R/. Plan: tickets/kit/KIT-403.md. A copy of kit366_calibration.R edited as that file was
# from kit349_worker_run.R, so the KIT-366 file and its recorded run stay byte-identical.
#
# One full fit per data set is trained in process with the shipped defaults (five seeds, slow convergence), and the shipped
# `integrationSupport()` is called on it in process, once per arm:
#  - shipped   the sample unit: `aligned$batch` is NULL, so the shipped picker leaves out single samples (12 and 24 samples) or
#              ten folds (36 and 100). Run with the shipped batch share limit (it has no effect on this unit);
#  - fold      (arm 1) four balanced folds: the harness supplies a fold label vector as `aligned$batch`; the shipped picker takes
#              it as a batch unit of four units and four refits. Dealing is deterministic and has no seed (`kit403Folds`):
#              within each group, samples in their order are dealt round-robin to folds 1 to 4, the rotation continuing from the
#              end of the previous group;
#  - lowest07  (arm 2) the lowest refit correlation 0.7 in place of 0.5 on the shipped refits: recomputed from the stored
#              median, lowest, share and share-limit columns, no extra training. The same columns at (0.8, 0.5) must reproduce
#              the shipped statuses on every factor (checked on every row; it cannot detect an ignored threshold argument, the
#              known-answer test does);
#  - batch4 / batch3  the declared batches of the layout (four batches of a quarter; three batches of a third) as the unit, the
#              shipped thresholds, the batch share limit INTEGRATION_SUPPORT_MAX_BATCH_SHARE of the package namespace replaced
#              by 1 for the call (`kit403WithBatchShare`: unlockBinding and assign in asNamespace("MultiScholaR"), restored with
#              on.exit and read back after every call). Not an arm of the sequence.
#  The fold and batch arms use the same override. Every result row is checked: the unit chosen, the largest share left out (to
#  the fraction of the layout), and the membership of every left-out unit equal the design's plan (the fold arm's membership
#  equals the dealt folds and differs from the declared batches; the batch arm's equals the layout's batches); a mismatch means
#  the override did not take effect: the data set is written as `override_failure` and the job stops (instrument failure).
#  Membership is recorded on every row: for each left-out unit a short hash of its sorted sample names, and the plan's hash.
#
# Seeds (fixed before any run; n samples, r replicate 1 to 100, L = 1 four-batch layout, 2 three-batch layout):
#   noise and continuous scores   planted 2,000,000 + r + 1000 n;  null 3,000,000 + r + 1000 n
#   batch-confined scores         4,000,000 + r + 1000 n + 200 L
#   lifecycle                     5,000,000 / 6,000,000 / 7,000,000 in place of 2,000,000 / 3,000,000 / 4,000,000
#   MOFA2                         the shipped defaults (seed 20261119 and the next four); no other seed is tried
#   folds                         no seed (deterministic dealing)
#   (KIT-366's ranges end near 568,000; none overlaps.)
# The batch-confined factor has scores N(0, 1) in the first batch, as KIT-366 (KIT403_CONFINED_SD; amendment 2026-12-14, owner
# OD-1 option A): one batch pattern of about 1 to 2% of the variance against the continuous factor's 5 to 6% at three views of
# 500 features. The equal-strength pattern of the first lifecycle (sd sqrt(number of batches)) made the two planted factors
# identifiable only up to a rotation and is withdrawn.
#
# Run (through the bundle's launcher, which sets RETICULATE_PYTHON):
#   Rscript kit403_calibration.R run out=<dir> id=<job id> n=<12|24|36|100> cells=<cells> [lifecycle=true] [failing=true]
#       [deadline=<seconds>]
#     cells: layout/p<range>/n<range> joined by ";" (p: planted replicates, n: null replicates; a range is 1-30 or 3). Layout 1
#       is the four-batch layout, layout 2 the three-batch layout (24 and 36 only; planted only). A noise-only data set at 24 or
#       36 samples also gets the three-batch batch arm on the same fit. Cells run in the order given, so the cost-measuring
#       data sets are listed first.
#     failing: one data set whose input makes the fit throw, run first (proves failure is a row).
#     deadline: no data set is started after this many seconds (the rest are written as `budget_stop`).
#   Rscript kit403_calibration.R summarise in=<dir with the jobs' files> out=<dir> stage=<lifecycle|counted>
# Writes kit403-factors-<id>.tsv (one row per trained factor per data set per arm) and kit403-datasets-<id>.tsv, and from
# `summarise` kit403-factors-all.tsv, kit403-studies.tsv, kit403-cells.tsv, kit403-arms.tsv, kit403-paired.tsv, kit403-side.tsv,
# kit403-seconds.tsv and kit403-decision.txt (at the lifecycle stage marked "lifecycle, not a rate").
#
# JOB MAP (counted run; written after lifecycle 2, comment-only commit; tickets/kit/KIT-403.md, "Counted job map 2026-12-14"):
#   job id    n    cells (layout/p|n range; n = noise only, p = planted; 2 = three-batch layout)       deadline s
#   c12-1     12   1/n1-34;1/p1-34                                                                    8870
#   c12-2     12   1/n35-67;1/p35-67                                                                  8600
#   c12-3     12   1/n68-100;1/p68-100                                                                8600
#   c24-1     24   1/n1-15;1/p1-15;2/p1-15                                                            9120
#   c24-2     24   1/n16-30;1/p16-30;2/p16-30                                                         9120
#   c24-3     24   1/n31-44;1/p31-44;2/p31-44                                                         8510
#   c24-4     24   1/n45-58;1/p45-58;2/p45-58                                                         8510
#   c24-5     24   1/n59-72;1/p59-72;2/p59-72                                                         8510
#   c24-6     24   1/n73-86;1/p73-86;2/p73-86                                                         8510
#   c24-7     24   1/n87-100;1/p87-100;2/p87-100                                                      8510
#   c36-1     36   1/n1-17;1/p1-17;2/p1-17                                                            9260
#   c36-2     36   1/n18-34;1/p18-34;2/p18-34                                                         9260
#   c36-3     36   1/n35-51;1/p35-51;2/p35-51                                                         9260
#   c36-4     36   1/n52-68;1/p52-68;2/p52-68                                                         9260
#   c36-5     36   1/n69-84;1/p69-84;2/p69-84                                                         8710
#   c36-6     36   1/n85-100;1/p85-100;2/p85-100                                                      8710
#   c100-1    100  1/n1-10;1/p1-10                                                                    7010
#   c100-2    100  1/n11-20;1/p11-20                                                                  7010
#   c100-3    100  1/n21-30;1/p21-30                                                                  7010
#   c100-4    100  1/n31-40;1/p31-40                                                                  7010
#   c100-5    100  1/n41-50;1/p41-50                                                                  7010
#   c100-6    100  1/n51-60;1/p51-60                                                                  7010
#   c100-7    100  1/n61-70;1/p61-70                                                                  7010
#   c100-8    100  1/n71-80;1/p71-80                                                                  7010
#   c100-9    100  1/n81-90;1/p81-90                                                                  7010
#   c100-10   100  1/n91-100;1/p91-100                                                                7010
#   26 jobs, timeout 170 min, ordered noise-only first and planted last in every job; deadline = factor x (projected compute minus the last data set),
#   factor 1.70 at 12 samples, 1.50 at 24 and 36, 1.30 at 100 (coordinator budget reading and audit LJ403-01; 51 runner-hours is the projection cap).
#   Set-up 660 s + deadline + longest data set (131, 269, 217, 319 s at 12, 24, 36, 100) summed over the jobs plus 360 s: worst case 65.5 runner-hours;
#   expected billed spend about 46 runner-hours; the longest job needs 10,137 s, within the timeout.

KIT403_CONFINED_SD <- 1

KIT403_LAYOUTS <- list(
    `12` = list(list(sizes = rep(3L, 4L), label = "4x3")),
    `24` = list(list(sizes = rep(6L, 4L), label = "4x6"), list(sizes = rep(8L, 3L), label = "3x8")),
    `36` = list(list(sizes = rep(9L, 4L), label = "4x9"), list(sizes = rep(12L, 3L), label = "3x12")),
    `100` = list(list(sizes = rep(25L, 4L), label = "4x25")))
KIT403_SIZES <- c(12L, 24L, 36L, 100L)
KIT403_VIEWS <- 3L
KIT403_FEATURES <- 500L
KIT403_MATCH <- 0.9
KIT403_SENSITIVITY <- 0.95
KIT403_PARTLY <- 0.5
KIT403_SHARE_OVERRIDE <- 1
KIT403_FOLDS <- 4L
KIT403_FS_LIMIT <- 0.10
KIT403_MIN_RECOVERED <- 60L
KIT403_MIN_RECOVERY <- 0.7
KIT403_MAX_NOT_ASSESSABLE <- 0.10
KIT403_ARMS <- c("shipped", "fold", "lowest07", "batch4", "batch3")
# Two-sided Clopper-Pearson levels: 95% for the shipped reference and the batch cells; arm 1 one-sided 0.024 (two-sided 0.952);
# arm 2 one-sided 0.001 (two-sided 0.998) (VAL-923 as amended by VAL-932).
KIT403_LEVELS <- c(shipped = 0.95, fold = 1 - 2 * 0.024, lowest07 = 1 - 2 * 0.001, batch4 = 0.95, batch3 = 0.95)

kit403_matcher_file <- if (exists("kit403_matcher", inherits = FALSE)) kit403_matcher else {
    candidates <- c(if (requireNamespace("testthat", quietly = TRUE)) file.path(testthat::test_path("..", "testdata", "integration"), "factor_matching.R"),
        file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])), "factor_matching.R"))
    candidates[file.exists(candidates)][1L]
}
source(kit403_matcher_file, local = TRUE)

kit403Ns <- function(name) get(name, envir = asNamespace("MultiScholaR"))

# --- design ---

#' Samples, batches and groups of a layout. Two groups; within a batch the sizes differ by at most one and an odd batch
#' gives its extra sample to alternate groups from one batch to the next.
kit403Design <- function(sizes) {
    n <- sum(sizes)
    samples <- sprintf("S%03d", seq_len(n))
    batch <- rep(sprintf("B%d", seq_along(sizes)), sizes)
    group <- character(n)
    odd_seen <- 0L
    at <- 0L
    for (b in seq_along(sizes)) {
        m <- sizes[[b]]
        first <- "A"
        if (m %% 2L == 1L) {
            first <- if (odd_seen %% 2L == 0L) "A" else "B"
            odd_seen <- odd_seen + 1L
        }
        other <- if (identical(first, "A")) "B" else "A"
        group[at + seq_len(m)] <- rep(c(first, other), length.out = m)
        at <- at + m
    }
    list(samples = samples, batch = stats::setNames(batch, samples), group = stats::setNames(group, samples), sizes = sizes)
}

#' The four balanced folds (arm 1): within each group, samples in their order are dealt round-robin to folds 1 to 4,
#' continuing the rotation from the end of the previous group. No seed.
kit403Folds <- function(group, folds = KIT403_FOLDS) {
    fold <- integer(length(group))
    at <- 0L
    for (g in sort(unique(group))) {
        idx <- which(group == g)
        fold[idx] <- (at + seq_along(idx) - 1L) %% folds + 1L
        at <- at + length(idx)
    }
    sprintf("F%d", fold)
}

kit403Seeds <- function(type, n, r, L, lifecycle) {
    shift <- if (isTRUE(lifecycle)) 3000000L else 0L
    list(noise = as.integer(2000000L + shift + (if (identical(type, "null")) 1000000L else 0L) + r + 1000L * n),
        confined = as.integer(4000000L + shift + r + 1000L * n + 200L * L))
}

kit403SetSeed <- function(seed) set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")

kit403BatchArm <- function(design) sprintf("batch%d", length(design$sizes))

#' The unit left out and its units, as the design says, for an arm: the samples in groups.
kit403ExpectedUnits <- function(arm, design) {
    samples <- design$samples
    switch(arm,
        shipped = if (length(samples) > 24L) unname(split(samples, (seq_along(samples) - 1L) %% 10L + 1L)) else as.list(samples),
        fold = unname(split(samples, kit403Folds(unname(design$group[samples])))),
        batch4 = ,
        batch3 = unname(split(samples, factor(unname(design$batch[samples]), levels = unique(unname(design$batch[samples]))))),
        stop("unknown arm: ", arm))
}

#' The largest unit left out, as a share of the study, that the design says for an arm.
kit403ExpectedShare <- function(arm, sizes) {
    n <- sum(sizes)
    switch(arm,
        shipped = if (n > 24L) ceiling(n / 10) / n else 1 / n,
        fold = ceiling(n / KIT403_FOLDS) / n,
        max(sizes) / n)
}

#' A short deterministic hash of a character vector (two polynomial hashes mod primes, 16 hex characters). Base R only.
kit403Hash <- function(x) {
    codes <- utf8ToInt(paste(x, collapse = "\r"))
    h <- c(5381, 52711)
    for (code in codes) h <- (h * c(33, 31) + code) %% c(2147483647, 2147483629)
    sprintf("%08x%08x", as.integer(h[[1L]]), as.integer(h[[2L]]))
}

#' Each unit as one string of its sorted sample names (order of the units not significant when compared as a set).
kit403UnitKeys <- function(units) unname(vapply(units, function(u) paste(sort(u), collapse = ","), character(1)))

kit403SamePlan <- function(a, b) identical(sort(kit403UnitKeys(a)), sort(kit403UnitKeys(b)))

#' Membership recorded on a row: the unit sizes, a short hash of each unit's sorted sample names, and the plan's hash.
kit403PlanSummary <- function(units) {
    list(unit_sizes = paste(lengths(units), collapse = ";"),
        unit_hashes = paste(vapply(units, function(u) kit403Hash(sort(u)), character(1)), collapse = ";"),
        plan_hash = kit403Hash(sort(kit403UnitKeys(units))))
}

#' Synthetic data of one data set: three views of 500 features, noise sd 1; `planted`: one continuous factor (standard normal
#' scores, loadings 0.5 to 1 on 10% of the features, shared over the views) and one batch-confined factor (scores N(0, s^2) in
#' the first batch, s the square root of the number of batches, zero elsewhere, loadings 0.5 to 1 on 10% of the features);
#' `null`: noise only. The variance explained by each planted factor is returned.
kit403Data <- function(spec, design) {
    n <- length(design$samples)
    p <- KIT403_FEATURES
    k <- round(0.1 * p)
    seeds <- kit403Seeds(spec$type, n, spec$r, spec$L, spec$lifecycle)
    planted <- identical(spec$type, "planted")
    kit403SetSeed(seeds$noise)
    continuous <- stats::rnorm(n)
    noise <- list()
    centre <- list()
    load_continuous <- list()
    for (v in seq_len(KIT403_VIEWS)) {
        at <- sample.int(p, k)
        loading <- numeric(p)
        loading[at] <- stats::runif(k, 0.5, 1) * sample(c(-1, 1), k, TRUE)
        load_continuous[[v]] <- loading
        centre[[v]] <- stats::rnorm(p, 12, 2)
        noise[[v]] <- matrix(stats::rnorm(p * n), p, n)
    }
    confined <- numeric(n)
    load_confined <- list()
    if (planted) {
        kit403SetSeed(seeds$confined)
        first <- which(design$batch == "B1")
        confined[first] <- KIT403_CONFINED_SD * stats::rnorm(length(first))
        for (v in seq_len(KIT403_VIEWS)) {
            at <- sample.int(p, k)
            loading <- numeric(p)
            loading[at] <- stats::runif(k, 0.5, 1) * sample(c(-1, 1), k, TRUE)
            load_confined[[v]] <- loading
        }
    }
    raw <- list()
    explained <- c(continuous = 0, confined = 0, total = 0)
    for (v in seq_len(KIT403_VIEWS)) {
        values <- centre[[v]] + noise[[v]]
        part_continuous <- if (planted) outer(load_continuous[[v]], continuous) else 0 * values
        part_confined <- if (planted) outer(load_confined[[v]], confined) else 0 * values
        values <- values + part_continuous + part_confined
        ss <- function(m) sum((m - rowMeans(m))^2)
        explained <- explained + c(ss(part_continuous), ss(part_confined), ss(values))
        dimnames(values) <- list(sprintf("view%d_f%03d", v, seq_len(p)), design$samples)
        raw[[sprintf("view%d", v)]] <- values
    }
    list(raw = raw, planted = if (planted) cbind(continuous = continuous, confined = confined) else NULL,
        explained = c(continuous = if (planted) explained[["continuous"]] / explained[["total"]] else NA_real_,
            confined = if (planted) explained[["confined"]] / explained[["total"]] else NA_real_),
        seeds = seeds, design = design)
}

#' A data set whose input makes the fit throw (character values).
kit403FailingData <- function(design) {
    n <- length(design$samples)
    views <- list(view1 = matrix(rep("x", KIT403_FEATURES * n), KIT403_FEATURES, n,
        dimnames = list(sprintf("view1_f%03d", seq_len(KIT403_FEATURES)), design$samples)))
    list(raw = views, planted = NULL, explained = c(continuous = NA_real_, confined = NA_real_), design = design,
        seeds = list(noise = NA_integer_, confined = NA_integer_), failing = TRUE)
}

# --- the harness override ---

#' Run `code()` with the batch share limit of the package namespace replaced by `value`; the original is restored with
#' on.exit, also after an error.
kit403WithBatchShare <- function(value, code) {
    ns <- asNamespace("MultiScholaR")
    name <- "INTEGRATION_SUPPORT_MAX_BATCH_SHARE"
    original <- get(name, envir = ns)
    put <- function(x) {
        unlockBinding(name, ns)
        assign(name, x, envir = ns)
        lockBinding(name, ns)
    }
    put(value)
    on.exit(put(original), add = TRUE)
    code()
}

kit403OverrideFailure <- function(message) {
    structure(class = c("kit403_override_failure", "error", "condition"), list(message = message, call = NULL))
}

#' The status of each factor from the stored columns: the shipped rule (`not_supported` when the lowest refit correlation is
#' below `lowest_min` or the median below `median_min`, or the largest single-sample share is over its limit; `not_assessed`
#' without a lowest correlation). The rule is `<`: a correlation of exactly the minimum stays supported.
kit403Status <- function(median_correlation, lowest_correlation, largest_sample_share, largest_sample_limit,
                         median_min = 0.8, lowest_min = 0.5) {
    unstable <- !is.na(lowest_correlation) & (lowest_correlation < lowest_min | median_correlation < median_min)
    single <- !is.na(largest_sample_share) & !is.na(largest_sample_limit) & largest_sample_share > largest_sample_limit
    ifelse(is.na(lowest_correlation), "not_assessed", ifelse(unstable | single, "not_supported", "supported"))
}

#' The reason of each factor as the shipped table writes it, from the stored columns.
kit403Reason <- function(median_correlation, lowest_correlation, largest_sample_share, largest_sample_limit,
                         median_min = 0.8, lowest_min = 0.5) {
    unstable <- !is.na(lowest_correlation) & (lowest_correlation < lowest_min | median_correlation < median_min)
    single <- !is.na(largest_sample_share) & !is.na(largest_sample_limit) & largest_sample_share > largest_sample_limit
    status <- kit403Status(median_correlation, lowest_correlation, largest_sample_share, largest_sample_limit, median_min, lowest_min)
    ifelse(status == "not_supported", paste0(ifelse(unstable, "unstable", ""), ifelse(unstable & single, ",", ""),
        ifelse(single, "single_sample", "")), ifelse(status == "not_assessed", "refits_failed", ""))
}

#' The shipped support check for one arm, with the per-row checks of the design. `design` is the layout of the arm.
kit403Support <- function(arm, design, views, fit, options, scaling) {
    ns <- asNamespace("MultiScholaR")
    name <- "INTEGRATION_SUPPORT_MAX_BATCH_SHARE"
    before <- get(name, envir = ns)
    samples <- rownames(fit$factors)
    forced <- !identical(arm, "shipped")
    batch <- switch(arm, shipped = NULL, fold = stats::setNames(kit403Folds(unname(design$group[samples])), samples), design$batch)
    aligned <- list(views = views, samples = data.frame(biological_sample = design$samples,
        group = unname(design$group[design$samples]), stringsAsFactors = FALSE), batch = batch)
    trace_env <- new.env()
    trace_env$iterations <- integer()
    base_trainer <- kit403Ns("integrationTrainMofa")
    trainer <- function(views, options) {
        out <- base_trainer(views, options)
        trace_env$iterations <- c(trace_env$iterations, as.integer(out$iterations))
        out
    }
    inside <- NA_real_
    run <- function() {
        inside <<- get(name, envir = ns)
        groups <- aligned$samples$group[match(samples, aligned$samples$biological_sample)]
        plan <- kit403Ns("integrationLeaveOutUnits")(samples, aligned$batch, groups)
        support <- kit403Ns("integrationSupport")(aligned, fit, trainer, options, scaling, TRUE)
        list(plan = plan, support = support)
    }
    started <- proc.time()[["elapsed"]]
    res <- if (forced) kit403WithBatchShare(KIT403_SHARE_OVERRIDE, run) else run()
    seconds <- proc.time()[["elapsed"]] - started
    after <- get(name, envir = ns)
    units <- res$plan$units
    got <- max(lengths(units)) / length(samples)
    expected <- kit403ExpectedShare(arm, design$sizes)
    unit_expected <- if (identical(arm, "shipped")) "sample" else "batch"
    problems <- c(
        if (!identical(after, before)) "the batch share limit was not restored",
        if (forced && !identical(inside, KIT403_SHARE_OVERRIDE)) "the batch share override was not in force",
        if (!identical(res$plan$unit, unit_expected)) sprintf("the picker chose the %s unit, not %s", res$plan$unit, unit_expected),
        if (is.null(res$support) || !identical(res$support$unit, unit_expected)) "the support check used another unit",
        if (!isTRUE(all.equal(got, expected))) sprintf("share left out %.4f, design %.4f", got, expected),
        if (!kit403SamePlan(units, kit403ExpectedUnits(arm, design))) "the left-out units are not the design's plan",
        if (identical(arm, "fold") && kit403SamePlan(units, kit403ExpectedUnits("batch4", design))) "the fold arm used the declared batches",
        if (!is.null(res$support) && res$support$refits + res$support$failed != length(units)) "refits do not equal units")
    if (length(problems)) stop(kit403OverrideFailure(sprintf("arm %s: %s", arm, paste(problems, collapse = "; "))))
    table <- res$support$table
    identity <- kit403Status(table$median_correlation, table$lowest_correlation, table$largest_sample_share,
        table$largest_sample_limit, 0.8, 0.5)
    if (!identical(identity, table$status)) {
        stop(kit403OverrideFailure(sprintf("arm %s: the stored columns at (0.8, 0.5) do not reproduce the shipped statuses", arm)))
    }
    list(support = res$support, share = got, seconds = seconds, plan = kit403PlanSummary(units), units_total = length(units),
        iterations = trace_env$iterations, limit_before = before, limit_inside = inside, limit_after = after)
}

# --- classes of the trained factors ---

#' The class of each trained factor: the planted score it is matched to (`continuous`, `confined`), `unplanted` when its largest
#' |r| with any planted score is below 0.5, else `partly` (not matched, largest |r| at least 0.5: includes a factor with |r| of
#' at least 0.9 that lost a conflict, since the matcher has no fallback).
#' @param abs_r Matrix of absolute correlations, planted scores in rows, trained factors in columns (named).
#' @param owner The matched score per matched factor (named by factor).
kit403FactorClasses <- function(abs_r, owner) {
    best <- apply(abs_r, 2L, function(x) if (all(is.na(x))) 0 else max(x, na.rm = TRUE))
    matched <- owner[colnames(abs_r)]
    unname(ifelse(!is.na(matched), matched, ifelse(best < KIT403_PARTLY, "unplanted", "partly")))
}

# --- one data set ---

kit403Columns <- c("dataset_id", "lifecycle", "type", "n", "layout", "layout_label", "r", "status", "message", "seed_noise",
    "seed_confined", "var_continuous", "var_confined", "factors_trained", "fit_iterations", "fit_round_limit",
    "recovered_continuous_90", "recovered_confined_90", "recovered_continuous_95", "recovered_confined_95", "fit_seconds",
    "seconds_shipped", "seconds_fold", "seconds_batch4", "seconds_batch3", "total_seconds", "refits_failed_shipped",
    "refits_failed_fold", "refits_failed_batch4", "refits_failed_batch3", "refit_round_limit_shipped", "refit_round_limit_fold",
    "refit_round_limit_batch4", "refit_round_limit_batch3", "plan_hash_shipped", "plan_hash_fold", "plan_hash_batch4",
    "plan_hash_batch3", "limit_before", "limit_inside", "limit_after")

kit403DatasetRow <- function(spec, id, status, message = "", values = list()) {
    row <- stats::setNames(rep(list(NA), length(kit403Columns)), kit403Columns)
    row$dataset_id <- id
    row$lifecycle <- isTRUE(spec$lifecycle)
    row$type <- spec$type
    row$n <- spec$n
    row$layout <- spec$L
    row$layout_label <- KIT403_LAYOUTS[[as.character(spec$n)]][[spec$L]]$label
    row$r <- spec$r
    row$status <- status
    row$message <- gsub("[\t\r\n]+", " ", message)
    for (name in names(values)) row[[name]] <- values[[name]]
    as.data.frame(row, stringsAsFactors = FALSE)
}

kit403DatasetId <- function(spec) {
    sprintf("%sn%d-L%d-%s-r%03d", if (isTRUE(spec$lifecycle)) "lc-" else "", spec$n, spec$L, spec$type, spec$r)
}

kit403Dataset <- function(spec) {
    id <- kit403DatasetId(spec)
    layout <- KIT403_LAYOUTS[[as.character(spec$n)]][[spec$L]]
    design <- kit403Design(layout$sizes)
    started <- proc.time()[["elapsed"]]
    data <- if (isTRUE(spec$failing)) kit403FailingData(design) else kit403Data(spec, design)
    defaults <- lapply(kit403Ns("integrationMofaParameterSpec")(), function(entry) entry$default)
    options <- kit403Ns("integrationMofaOptions")(defaults)
    scaling <- defaults$scaling
    trainer <- kit403Ns("integrationTrainMofa")
    views <- if (isTRUE(spec$failing)) data$raw else lapply(data$raw, kit403Ns("integrationZscoreRows"))
    # the full model: the declared seed and the next four (as `integrationModelFromAligned` does)
    fit <- trainer(views, options)
    fit_iterations <- as.integer(fit$iterations)
    for (seed in options$seed + seq_len(defaults$training_seeds - 1L)) {
        other <- trainer(views, utils::modifyList(options, list(seed = as.integer(seed), factors_only = TRUE)))
        fit_iterations <- c(fit_iterations, as.integer(other$iterations))
    }
    fit_seconds <- proc.time()[["elapsed"]] - started
    round_limit <- function(iterations) sum(as.integer(iterations) >= as.integer(defaults$maxiter))
    trained <- as.matrix(fit$factors)
    classes <- list()
    recovered <- list()
    abs_r <- list(continuous = rep(NA_real_, ncol(trained)), confined = rep(NA_real_, ncol(trained)))
    for (cut in c("90", "95")) {
        threshold <- if (identical(cut, "90")) KIT403_MATCH else KIT403_SENSITIVITY
        if (is.null(data$planted)) {
            classes[[cut]] <- rep("unplanted", ncol(trained))
            recovered[[cut]] <- c(continuous = NA, confined = NA)
            next
        }
        planted <- data$planted
        rownames(planted) <- design$samples
        matched <- matchFactorsToScores(planted, trained, threshold)
        mt <- matched$table
        owner <- stats::setNames(mt$score[mt$matched], mt$factor[mt$matched])
        classes[[cut]] <- kit403FactorClasses(matched$r, owner)
        recovered[[cut]] <- stats::setNames(mt$matched[match(c("continuous", "confined"), mt$score)], c("continuous", "confined"))
        if (identical(cut, "90")) {
            abs_r$continuous <- unname(matched$r["continuous", colnames(trained)])
            abs_r$confined <- unname(matched$r["confined", colnames(trained)])
        }
    }
    # the arms run on this fit: the sample unit and four folds on the four-batch layout (always), the declared batches of the
    # layout, and, for a noise-only data set at 24 or 36 samples, the three-batch layout of the same samples
    plan <- list()
    if (spec$L == 1L) {
        plan$shipped <- list(design = design, label = layout$label)
        plan$fold <- list(design = design, label = layout$label)
    }
    plan[[kit403BatchArm(design)]] <- list(design = design, label = layout$label)
    if (spec$L == 1L && identical(spec$type, "null") && length(KIT403_LAYOUTS[[as.character(spec$n)]]) > 1L) {
        other_layout <- KIT403_LAYOUTS[[as.character(spec$n)]][[2L]]
        plan$batch3 <- list(design = kit403Design(other_layout$sizes), label = other_layout$label)
    }
    units <- list()
    for (arm in intersect(c("shipped", "fold", "batch4", "batch3"), names(plan))) {
        units[[arm]] <- kit403Support(arm, plan[[arm]]$design, views, fit, options, scaling)
    }
    rows <- function(arm, table, u, label, unit) {
        at <- match(table$factor, colnames(trained))
        data.frame(dataset_id = id, lifecycle = isTRUE(spec$lifecycle), type = spec$type, n = spec$n, layout = spec$L,
            layout_label = layout$label, r = spec$r, arm = arm, unit = unit, batch_layout = label, share_left_out = u$share,
            units_total = u$units_total, unit_sizes = u$plan$unit_sizes, unit_hashes = u$plan$unit_hashes,
            plan_hash = u$plan$plan_hash, refits = table$refits, refits_failed = u$support$failed, factor = table$factor,
            class90 = classes[["90"]][at], class95 = classes[["95"]][at], abs_r_continuous = abs_r$continuous[at],
            abs_r_confined = abs_r$confined[at], status = table$status, reason = table$reason,
            median_correlation = table$median_correlation, lowest_correlation = table$lowest_correlation,
            largest_sample_share = table$largest_sample_share, largest_sample_limit = table$largest_sample_limit,
            var_continuous = data$explained[["continuous"]], var_confined = data$explained[["confined"]],
            stringsAsFactors = FALSE)
    }
    factors <- list()
    for (arm in names(units)) {
        u <- units[[arm]]
        factors[[arm]] <- rows(arm, u$support$table, u, plan[[arm]]$label, if (identical(arm, "shipped")) "sample" else "batch")
        if (identical(arm, "shipped")) {
            t <- u$support$table
            t$status <- kit403Status(t$median_correlation, t$lowest_correlation, t$largest_sample_share, t$largest_sample_limit, 0.8, 0.7)
            t$reason <- kit403Reason(t$median_correlation, t$lowest_correlation, t$largest_sample_share, t$largest_sample_limit, 0.8, 0.7)
            factors$lowest07 <- rows("lowest07", t, u, plan[[arm]]$label, "sample")
        }
    }
    factors <- do.call(rbind, unname(factors))
    total <- proc.time()[["elapsed"]] - started
    values <- list(seed_noise = data$seeds$noise, seed_confined = data$seeds$confined,
        var_continuous = data$explained[["continuous"]], var_confined = data$explained[["confined"]],
        factors_trained = ncol(trained), fit_iterations = paste(fit_iterations, collapse = ";"),
        fit_round_limit = round_limit(fit_iterations),
        recovered_continuous_90 = recovered[["90"]][["continuous"]], recovered_confined_90 = recovered[["90"]][["confined"]],
        recovered_continuous_95 = recovered[["95"]][["continuous"]], recovered_confined_95 = recovered[["95"]][["confined"]],
        fit_seconds = round(fit_seconds, 1), total_seconds = round(total, 1))
    for (arm in names(units)) {
        u <- units[[arm]]
        values[[paste0("seconds_", arm)]] <- round(u$seconds, 1)
        values[[paste0("refits_failed_", arm)]] <- u$support$failed
        values[[paste0("refit_round_limit_", arm)]] <- round_limit(u$iterations)
        values[[paste0("plan_hash_", arm)]] <- u$plan$plan_hash
    }
    forced <- units[[intersect(c("batch4", "batch3"), names(units))[[1L]]]]
    values$limit_before <- forced$limit_before
    values$limit_inside <- forced$limit_inside
    values$limit_after <- forced$limit_after
    list(dataset = kit403DatasetRow(spec, id, "ok", values = values), factors = factors)
}

# --- the run ---

kit403ParseArgs <- function(args) {
    at <- regexpr("=", args, fixed = TRUE)
    stats::setNames(as.list(substring(args, at + 1L)), substr(args, 1L, at - 1L))
}

kit403ParseRange <- function(x) {
    unlist(lapply(strsplit(x, ",", fixed = TRUE)[[1L]], function(part) {
        if (grepl("-", part, fixed = TRUE)) {
            b <- as.integer(strsplit(part, "-", fixed = TRUE)[[1L]])
            seq.int(b[[1L]], b[[2L]])
        } else as.integer(part)
    }))
}

#' Data set specifications of a job: cells "layout/p1-30/n1-10;layout/..." for a given n, in the order given. The failing data
#' set, when asked for, comes first (a deadline cannot cut it off).
kit403Specs <- function(n, cells, lifecycle, failing) {
    specs <- list()
    if (failing) specs[[1L]] <- list(n = n, L = 1L, type = "planted", r = 99L, lifecycle = lifecycle, failing = TRUE)
    for (cell in strsplit(cells, ";", fixed = TRUE)[[1L]]) {
        parts <- strsplit(cell, "/", fixed = TRUE)[[1L]]
        L <- as.integer(parts[[1L]])
        if (is.na(L) || L < 1L || L > length(KIT403_LAYOUTS[[as.character(n)]])) stop("no such layout at n = ", n, ": ", cell)
        for (part in parts[-1L]) {
            type <- if (startsWith(part, "p")) "planted" else if (startsWith(part, "n")) "null" else stop("not a cell part: ", part)
            if (identical(type, "null") && L != 1L) stop("noise-only data sets run at layout 1 (layout 2 is an extra arm of them): ", cell)
            for (r in kit403ParseRange(substring(part, 2L))) {
                specs[[length(specs) + 1L]] <- list(n = n, L = L, type = type, r = r, lifecycle = lifecycle, failing = FALSE)
            }
        }
    }
    specs
}

kit403Append <- function(table, path) {
    if (is.null(table) || !nrow(table)) return(invisible(NULL))
    exists <- file.exists(path)
    utils::write.table(table, path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = !exists, append = exists)
}

kit403Run <- function(o) {
    suppressPackageStartupMessages(library(MultiScholaR))
    out <- o$out
    dir.create(out, recursive = TRUE, showWarnings = FALSE)
    out <- normalizePath(out, winslash = "/")
    id <- o$id
    n <- as.integer(o$n)
    lifecycle <- identical(o$lifecycle, "true")
    deadline <- if (!is.null(o$deadline)) as.numeric(o$deadline) else Inf
    specs <- kit403Specs(n, o$cells, lifecycle, identical(o$failing, "true"))
    writeLines(c(sprintf("job %s n %d lifecycle %s data sets %d", id, n, lifecycle, length(specs)),
        sprintf("MultiScholaR %s", as.character(utils::packageVersion("MultiScholaR"))),
        sprintf("INTEGRATION_SUPPORT_MAX_BATCH_SHARE shipped value %s", format(kit403Ns("INTEGRATION_SUPPORT_MAX_BATCH_SHARE"))),
        sprintf("RETICULATE_PYTHON %s", Sys.getenv("RETICULATE_PYTHON")),
        utils::capture.output(print(kit403Ns("integrationMofaVersions")()))), file.path(out, sprintf("kit403-job-%s.txt", id)))
    paths <- list(factors = file.path(out, sprintf("kit403-factors-%s.tsv", id)),
        datasets = file.path(out, sprintf("kit403-datasets-%s.tsv", id)))
    started <- proc.time()[["elapsed"]]
    stopped <- FALSE
    for (spec in specs) {
        id_set <- if (isTRUE(spec$failing)) sprintf("%sn%d-failing", if (lifecycle) "lc-" else "", n) else kit403DatasetId(spec)
        if (proc.time()[["elapsed"]] - started > deadline) {
            kit403Append(kit403DatasetRow(spec, id_set, "budget_stop", "not started: the job deadline passed"), paths$datasets)
            stopped <- TRUE
            next
        }
        result <- tryCatch(kit403Dataset(spec),
            kit403_override_failure = function(e) {
                kit403Append(kit403DatasetRow(spec, id_set, "override_failure", conditionMessage(e)), paths$datasets)
                stop(e)
            },
            error = function(e) {
                message("INSTRUMENT FAILURE ", id_set, ": ", conditionMessage(e))
                list(dataset = kit403DatasetRow(spec, id_set, "instrument_failure", conditionMessage(e),
                    list(total_seconds = round(proc.time()[["elapsed"]] - started, 1))), factors = NULL)
            })
        kit403Append(result$dataset, paths$datasets)
        kit403Append(result$factors, paths$factors)
        message(sprintf("%s: %s, %.1f s (job %.0f s)", id_set, result$dataset$status, result$dataset$total_seconds,
            proc.time()[["elapsed"]] - started))
    }
    if (stopped) quit(save = "no", status = 3L)
    invisible(NULL)
}

# --- summary and decision (reads the jobs' files; no model is trained) ---

#' A rate with its exact Clopper-Pearson interval (two-sided at `level`) and the verdict against its limit. FS (false support,
#' limit at most `limit`): `confirmed` when the upper bound is at most the limit, `clearly_fails` when the lower bound is above
#' it. SE (sensitivity, limit at least `limit`): `confirmed` when the lower bound is at least the limit, `clearly_fails` when the
#' upper bound is below it. Otherwise `unresolved`.
kit403Rate <- function(k, m, kind, limit, level) {
    interval <- if (m > 0L) as.numeric(stats::binom.test(k, m, conf.level = level)$conf.int) else c(NA_real_, NA_real_)
    value <- if (m > 0L) k / m else NA_real_
    verdict <- if (m == 0L) "unresolved" else if (identical(kind, "FS")) {
        if (interval[[2L]] <= limit) "confirmed" else if (interval[[1L]] > limit) "clearly_fails" else "unresolved"
    } else if (identical(kind, "SE")) {
        if (interval[[1L]] >= limit) "confirmed" else if (interval[[2L]] < limit) "clearly_fails" else "unresolved"
    } else stop("kind must be FS or SE")
    data.frame(k = k, m = m, value = value, lower = interval[[1L]], upper = interval[[2L]], verdict = verdict, stringsAsFactors = FALSE)
}

#' The guards of a size (a size that fails one is "too small to decide"): at least 60 recovered planted continuous factors,
#' recovery in at least 70% of the planted studies that ran, at most 10% of the noise-only studies not assessable.
kit403Guards <- function(recovered, planted_ok, null_ok, not_assessable) {
    recovery <- if (planted_ok > 0L) recovered / planted_ok else NA_real_
    na_share <- if (null_ok > 0L) not_assessable / null_ok else NA_real_
    list(recovery = recovery, not_assessable_share = na_share,
        ok = recovered >= KIT403_MIN_RECOVERED && isTRUE(recovery >= KIT403_MIN_RECOVERY) && isTRUE(na_share <= KIT403_MAX_NOT_ASSESSABLE))
}

#' The verdict of a size and arm, in this order of precedence: clearly fails (either rate), too small (a guard fails), confirmed
#' (both rates confirmed), unresolved.
kit403SizeVerdict <- function(fs_verdict, se_verdict, guards_ok) {
    if (any(c(fs_verdict, se_verdict) == "clearly_fails")) "clearly_fails" else if (!isTRUE(guards_ok)) "too_small" else
        if (all(c(fs_verdict, se_verdict) == "confirmed")) "confirmed" else "unresolved"
}

#' The verdict of an arm from its size verdicts (named by size): confirmed when every expected size is confirmed, fails when
#' any size clearly fails, else not confirmed (the sizes that are not confirmed are listed).
kit403ArmVerdict <- function(size_verdicts, sizes) {
    got <- stats::setNames(rep("missing", length(sizes)), sizes)
    known <- names(size_verdicts) %in% names(got)
    if (any(known)) got[names(size_verdicts)[known]] <- unname(size_verdicts[known])
    list(verdict = if (any(got == "clearly_fails")) "fails" else if (all(got == "confirmed")) "confirmed" else "not_confirmed",
        listed = names(got)[got != "confirmed"], sizes = got)
}

#' The terminal outcome of the rule part: a fallback order (arm 1 is tested first; arm 2 counts only when arm 1 is not confirmed).
kit403Terminal <- function(arm1, arm2) {
    if (identical(arm1, "confirmed")) "Folds confirmed"
    else if (identical(arm2, "confirmed")) "Lowest 0.7 confirmed"
    else if ("fails" %in% c(arm1, arm2)) "Neither confirmed, an arm fails"
    else "Neither confirmed, unresolved"
}

#' The share verdicts (read on the declared-batch unit): `batch4` at four sizes, `batch3` at 24 and 36.
kit403ShareVerdict <- function(arm_verdict, kind) {
    if (identical(kind, "batch4")) {
        if (identical(arm_verdict$verdict, "confirmed")) "25% is calibrated for this design"
        else if (identical(arm_verdict$verdict, "fails")) sprintf("25%% clearly fails at: %s (the owner decides a size condition)",
            paste(names(arm_verdict$sizes)[arm_verdict$sizes == "clearly_fails"], collapse = ", "))
        else "provisional, not calibrated"
    } else {
        if (identical(arm_verdict$verdict, "confirmed")) "candidate: a third from 24 samples (tested at 24 and 36 only)"
        else if (identical(arm_verdict$verdict, "fails")) "0.25 stays for every size (a third clearly fails)"
        else "unresolved: 0.25 stays"
    }
}

#' The study table: one row per data set and arm, from the per-factor table.
kit403Studies <- function(factors) {
    if (is.null(factors) || !nrow(factors)) return(NULL)
    rows <- lapply(split(factors, paste(factors$dataset_id, factors$arm)), function(f) {
        s <- f$status == "supported"
        cont <- f$class90 == "continuous"
        conf <- f$class90 == "confined"
        data.frame(dataset_id = f$dataset_id[[1L]], arm = f$arm[[1L]], type = f$type[[1L]], n = f$n[[1L]],
            layout = f$layout[[1L]], batch_layout = f$batch_layout[[1L]], r = f$r[[1L]], factors = nrow(f),
            supported = sum(s), not_supported = sum(f$status == "not_supported"), not_assessed = sum(f$status == "not_assessed"),
            any_supported = any(s), assessable = any(s) || !any(f$status == "not_assessed"),
            recovered_continuous = any(cont), continuous_status = if (any(cont)) f$status[cont][[1L]] else NA_character_,
            recovered_confined = any(conf), confined_status = if (any(conf)) f$status[conf][[1L]] else NA_character_,
            unplanted = sum(f$class90 == "unplanted"), unplanted_supported = sum(s & f$class90 == "unplanted"),
            partly = sum(f$class90 == "partly"), partly_supported = sum(s & f$class90 == "partly"),
            planted_supported = sum(s & (cont | conf)), stringsAsFactors = FALSE)
    })
    do.call(rbind, unname(rows))
}

#' Per size and arm: the two primary rates with their intervals and verdicts, the guards, the size verdict, and what was
#' excluded and counted (throws, budget stops, round-limit fits) from the data-set table.
kit403CellRates <- function(studies, datasets, sizes = KIT403_SIZES) {
    rows <- list()
    if (is.null(studies)) return(NULL)
    for (arm in KIT403_ARMS) for (n in sizes) {
        s <- studies[studies$arm == arm & studies$n == n, , drop = FALSE]
        if (!nrow(s)) next
        level <- KIT403_LEVELS[[arm]]
        nulls <- s[s$type == "null", , drop = FALSE]
        planted <- s[s$type == "planted", , drop = FALSE]
        assessable <- nulls[nulls$assessable, , drop = FALSE]
        fs <- kit403Rate(sum(assessable$any_supported), nrow(assessable), "FS", KIT403_FS_LIMIT, level)
        recovered <- planted[planted$recovered_continuous, , drop = FALSE]
        assessed <- recovered[recovered$continuous_status != "not_assessed", , drop = FALSE]
        se <- kit403Rate(sum(assessed$continuous_status == "supported"), nrow(assessed), "SE", if (n == 12L) 0.75 else 0.9, level)
        guards <- kit403Guards(nrow(recovered), nrow(planted), nrow(nulls), sum(!nulls$assessable))
        alt <- kit403Rate(sum(nulls$any_supported | !nulls$assessable), nrow(nulls), "FS", KIT403_FS_LIMIT, 0.95)
        d <- datasets[datasets$n == n, , drop = FALSE]
        d_null <- d[d$type == "null" & d$layout == 1L, , drop = FALSE]
        d_planted <- d[d$type == "planted" & d$layout == (if (identical(arm, "batch3")) 2L else 1L), , drop = FALSE]
        throws <- function(x) sum(x$status == "instrument_failure" & !grepl("failing$", x$dataset_id))
        refit_col <- paste0("refits_failed_", if (identical(arm, "lowest07")) "shipped" else arm)
        round_col <- paste0("refit_round_limit_", if (identical(arm, "lowest07")) "shipped" else arm)
        ok <- rbind(d_null[d_null$status == "ok", , drop = FALSE], d_planted[d_planted$status == "ok", , drop = FALSE])
        refits_failed <- sum(ok[[refit_col]] > 0L, na.rm = TRUE)
        thrown <- c(null = throws(d_null), planted = throws(d_planted))
        ran <- c(null = sum(d_null$status == "ok") + thrown[["null"]], planted = sum(d_planted$status == "ok") + thrown[["planted"]])
        bad <- any(thrown > 0.10 * pmax(ran, 1L)) || refits_failed > 0.10 * max(nrow(ok), 1L)
        rows[[length(rows) + 1L]] <- data.frame(arm = arm, n = n, level = level,
            fs_k = fs$k, fs_m = fs$m, fs_value = fs$value, fs_lower = fs$lower, fs_upper = fs$upper, fs_verdict = fs$verdict,
            se_k = se$k, se_m = se$m, se_value = se$value, se_lower = se$lower, se_upper = se$upper, se_verdict = se$verdict,
            recovered = nrow(recovered), planted_ok = nrow(planted), null_ok = nrow(nulls),
            recovered_not_assessed = sum(recovered$continuous_status == "not_assessed"), recovery = guards$recovery,
            not_assessable = sum(!nulls$assessable), not_assessable_share = guards$not_assessable_share,
            guards_ok = guards$ok, size_verdict = kit403SizeVerdict(fs$verdict, se$verdict, guards$ok),
            fs_not_assessable_as_failure_k = alt$k, fs_not_assessable_as_failure_value = alt$value,
            throws_null = thrown[["null"]], throws_planted = thrown[["planted"]],
            budget_stop_null = sum(d_null$status == "budget_stop"), budget_stop_planted = sum(d_planted$status == "budget_stop"),
            datasets_refits_failed = refits_failed, fits_round_limit = sum(ok$fit_round_limit, na.rm = TRUE),
            refits_round_limit = sum(ok[[round_col]], na.rm = TRUE), instrument_failure_cell = bad, stringsAsFactors = FALSE)
    }
    if (!length(rows)) return(NULL)
    do.call(rbind, rows)
}

#' Paired counts (exact McNemar, the counts and not a verdict) of false support and sensitivity between the shipped rule and
#' each arm, per size, on the same fit.
kit403Paired <- function(studies) {
    rows <- list()
    if (is.null(studies)) return(NULL)
    for (arm in c("fold", "lowest07")) for (n in KIT403_SIZES) {
        a <- studies[studies$arm == "shipped" & studies$n == n, , drop = FALSE]
        b <- studies[studies$arm == arm & studies$n == n, , drop = FALSE]
        if (!nrow(a) || !nrow(b)) next
        m <- merge(a, b, by = "dataset_id", suffixes = c("_shipped", "_arm"))
        for (rate in c("FS", "SE")) {
            if (identical(rate, "FS")) {
                keep <- (m$type_shipped == "null" & m$assessable_shipped & m$assessable_arm) %in% TRUE
                x <- m$any_supported_shipped[keep]
                y <- m$any_supported_arm[keep]
            } else {
                keep <- (m$type_shipped == "planted" & m$recovered_continuous_shipped & m$recovered_continuous_arm &
                    m$continuous_status_shipped != "not_assessed" & m$continuous_status_arm != "not_assessed") %in% TRUE
                x <- m$continuous_status_shipped[keep] == "supported"
                y <- m$continuous_status_arm[keep] == "supported"
            }
            n10 <- sum(x & !y)
            n01 <- sum(!x & y)
            rows[[length(rows) + 1L]] <- data.frame(n = n, arm = arm, rate = rate, studies = length(x), both = sum(x & y),
                shipped_only = n10, arm_only = n01, neither = sum(!x & !y),
                mcnemar_exact_p = if (n10 + n01 > 0L) stats::binom.test(n10, n10 + n01, 0.5)$p.value else NA_real_,
                stringsAsFactors = FALSE)
        }
    }
    if (!length(rows)) return(NULL)
    do.call(rbind, rows)
}

#' Reported beside the rates, deciding nothing: falsely supported factors per noise-only study (mean, count by number), the
#' per-factor rate with a study-level interval (ratio estimate), false support in planted studies (`unplanted` apart from `partly
#' recovered`), the share of supported factors that are planted, and P_B (the batch-confined factor, per arm, with its matched count).
kit403Side <- function(studies) {
    rows <- list()
    if (is.null(studies)) return(NULL)
    put <- function(n, arm, quantity, k = NA, m = NA, value = NA_real_, lower = NA_real_, upper = NA_real_) {
        rows[[length(rows) + 1L]] <<- data.frame(n = n, arm = arm, quantity = quantity, k = k, m = m, value = value,
            lower = lower, upper = upper, stringsAsFactors = FALSE)
    }
    ratio <- function(x, m) {
        studies_n <- length(x)
        total <- sum(m)
        if (studies_n < 2L || total == 0L) return(c(NA_real_, NA_real_, NA_real_))
        p <- sum(x) / total
        se <- sqrt(studies_n / (studies_n - 1) * sum((x - p * m)^2)) / total
        c(p, max(0, p - 1.96 * se), min(1, p + 1.96 * se))
    }
    for (arm in KIT403_ARMS) for (n in KIT403_SIZES) {
        s <- studies[studies$arm == arm & studies$n == n, , drop = FALSE]
        if (!nrow(s)) next
        nulls <- s[s$type == "null", , drop = FALSE]
        planted <- s[s$type == "planted", , drop = FALSE]
        if (nrow(nulls)) {
            put(n, arm, "supported_factors_per_noise_study", m = nrow(nulls), value = mean(nulls$supported))
            for (j in 0:3) put(n, arm, sprintf("noise_studies_with_%s_supported", if (j < 3) j else "3_or_more"),
                k = sum(if (j < 3) nulls$supported == j else nulls$supported >= j), m = nrow(nulls))
            r <- ratio(nulls$supported, nulls$factors - nulls$not_assessed)
            put(n, arm, "per_factor_false_rate_noise_studies", k = sum(nulls$supported), m = sum(nulls$factors - nulls$not_assessed),
                value = r[[1L]], lower = r[[2L]], upper = r[[3L]])
        }
        if (nrow(planted)) {
            put(n, arm, "planted_studies_unplanted_factors_supported", k = sum(planted$unplanted_supported), m = sum(planted$unplanted))
            put(n, arm, "planted_studies_partly_recovered_supported", k = sum(planted$partly_supported), m = sum(planted$partly))
            put(n, arm, "share_of_supported_factors_that_are_planted", k = sum(planted$planted_supported), m = sum(planted$supported))
            confined <- planted[planted$recovered_confined & planted$confined_status != "not_assessed", , drop = FALSE]
            pb <- if (nrow(confined)) stats::binom.test(sum(confined$confined_status == "supported"), nrow(confined))$conf.int else c(NA_real_, NA_real_)
            put(n, arm, "P_B_confined_factor_supported", k = sum(confined$confined_status == "supported"), m = nrow(confined),
                value = if (nrow(confined)) mean(confined$confined_status == "supported") else NA_real_,
                lower = pb[[1L]], upper = pb[[2L]])
        }
    }
    if (!length(rows)) return(NULL)
    do.call(rbind, rows)
}

#' Wall seconds per data set by size, layout and type (ok data sets): the measurements the projection of the counted run uses.
kit403Seconds <- function(datasets) {
    ok <- datasets[datasets$status == "ok", , drop = FALSE]
    if (!nrow(ok)) return(NULL)
    key <- unique(ok[c("n", "layout", "type")])
    rows <- lapply(seq_len(nrow(key)), function(i) {
        d <- ok[ok$n == key$n[[i]] & ok$layout == key$layout[[i]] & ok$type == key$type[[i]], , drop = FALSE]
        data.frame(n = key$n[[i]], layout = key$layout[[i]], type = key$type[[i]], datasets = nrow(d),
            mean_total_seconds = mean(d$total_seconds), mean_fit_seconds = mean(d$fit_seconds), stringsAsFactors = FALSE)
    })
    do.call(rbind, rows)
}

kit403Summarise <- function(o) {
    stage <- if (!is.null(o$stage)) o$stage else "counted"
    lifecycle <- identical(stage, "lifecycle")
    read <- function(prefix) {
        files <- list.files(o$`in`, pattern = sprintf("^kit403-%s-.*[.]tsv$", prefix), recursive = TRUE, full.names = TRUE)
        if (!length(files)) return(NULL)
        do.call(rbind, lapply(files, utils::read.delim, stringsAsFactors = FALSE, na.strings = "NA", quote = ""))
    }
    factors <- read("factors")
    datasets <- read("datasets")
    stopifnot(!is.null(factors), !is.null(datasets))
    factors <- factors[factors$lifecycle %in% lifecycle, , drop = FALSE]
    datasets <- datasets[datasets$lifecycle %in% lifecycle, , drop = FALSE]
    out <- o$out
    dir.create(out, recursive = TRUE, showWarnings = FALSE)
    put <- function(table, name) utils::write.table(table, file.path(out, name), sep = "\t", quote = FALSE, row.names = FALSE)
    studies <- kit403Studies(factors)
    cells <- kit403CellRates(studies, datasets)
    paired <- kit403Paired(studies)
    side <- kit403Side(studies)
    seconds <- kit403Seconds(datasets)
    stopifnot(!is.null(studies), !is.null(cells))
    # the study-level table must agree with the per-factor table
    reconcile <- c(factors = sum(studies$factors) == nrow(factors),
        supported = sum(studies$supported) == sum(factors$status == "supported"),
        not_supported = sum(studies$not_supported) == sum(factors$status == "not_supported"),
        not_assessed = sum(studies$not_assessed) == sum(factors$status == "not_assessed"),
        studies = nrow(studies) == nrow(unique(factors[c("dataset_id", "arm")])))
    put(factors, "kit403-factors-all.tsv")
    put(studies, "kit403-studies.tsv")
    put(cells, "kit403-cells.tsv")
    if (!is.null(paired)) put(paired, "kit403-paired.tsv")
    if (!is.null(side)) put(side, "kit403-side.tsv")
    if (!is.null(seconds)) put(seconds, "kit403-seconds.tsv")
    sizes_of <- function(arm) stats::setNames(cells$size_verdict[cells$arm == arm], cells$n[cells$arm == arm])
    verdicts <- list(
        shipped = kit403ArmVerdict(sizes_of("shipped"), KIT403_SIZES), fold = kit403ArmVerdict(sizes_of("fold"), KIT403_SIZES),
        lowest07 = kit403ArmVerdict(sizes_of("lowest07"), KIT403_SIZES), batch4 = kit403ArmVerdict(sizes_of("batch4"), KIT403_SIZES),
        batch3 = kit403ArmVerdict(sizes_of("batch3"), c(24L, 36L)))
    arms <- do.call(rbind, lapply(names(verdicts), function(arm) data.frame(arm = arm, verdict = verdicts[[arm]]$verdict,
        not_confirmed_sizes = paste(verdicts[[arm]]$listed, collapse = ","),
        sizes = paste(names(verdicts[[arm]]$sizes), verdicts[[arm]]$sizes, sep = "=", collapse = " "), stringsAsFactors = FALSE)))
    put(arms, "kit403-arms.tsv")
    terminal <- kit403Terminal(verdicts$fold$verdict, verdicts$lowest07$verdict)
    gate <- datasets[datasets$status == "ok" & datasets$type == "planted" & datasets$layout == 1L, , drop = FALSE]
    gate12 <- gate[gate$n == 12L & gate$r %in% 1:10, , drop = FALSE]
    gate_pool <- gate[(gate$n == 24L & gate$r %in% 1:3) | (gate$n == 36L & gate$r %in% 1:2) | (gate$n == 100L & gate$r == 1L), , drop = FALSE]
    gate12_k <- sum(gate12$recovered_continuous_90 %in% TRUE)
    gate_pool_k <- sum(gate_pool$recovered_continuous_90 %in% TRUE)
    gate_pass <- nrow(gate12) == 10L && nrow(gate_pool) == 6L && gate12_k >= 7L && gate_pool_k >= 5L
    mark <- if (lifecycle) "LIFECYCLE, NOT A RATE: no value below is a result of the calibration." else "COUNTED RUN"
    writeLines(c(mark,
        sprintf("stage %s; data sets %d (ok %d, instrument failures %d, budget stops %d, override failures %d)", stage, nrow(datasets),
            sum(datasets$status == "ok"), sum(datasets$status == "instrument_failure"), sum(datasets$status == "budget_stop"),
            sum(datasets$status == "override_failure")),
        sprintf("study table agrees with the factor table: %s (%s)", all(reconcile), paste(names(reconcile), reconcile, sep = "=", collapse = " ")),
        sprintf("arm 1 (four balanced folds, one-sided 0.024): %s; not confirmed sizes: %s", verdicts$fold$verdict, paste(verdicts$fold$listed, collapse = ",")),
        sprintf("arm 2 (lowest 0.7, one-sided 0.001; tested only if arm 1 is not confirmed): %s; not confirmed sizes: %s", verdicts$lowest07$verdict,
            paste(verdicts$lowest07$listed, collapse = ",")),
        sprintf("shipped rule: %s", verdicts$shipped$verdict),
        sprintf("terminal outcome of the rule part: %s", terminal),
        sprintf("share, 25%% at four batches: %s", kit403ShareVerdict(verdicts$batch4, "batch4")),
        sprintf("share, a third at 24 and 36 samples: %s", kit403ShareVerdict(verdicts$batch3, "batch3")),
        sprintf("continuous factor recovered (|r| >= 0.9): %d of %d four-batch planted data sets at 12 samples (lifecycle gate: at least 7 of 10); %d of %d pooled at 24, 36 and 100 samples (gate: at least 5 of 6)",
            gate12_k, nrow(gate12), gate_pool_k, nrow(gate_pool)),
        sprintf("continuous-recovery gate (lifecycle only; the counted run has no gate): %s", if (!lifecycle) "not applicable" else if (gate_pass) "PASS" else "FAIL"),
        sprintf("batch-confined pattern recovered (|r| >= 0.9) at 12 samples: %d of %d four-batch planted data sets (descriptive; P_B decides nothing)",
            sum(gate[gate$n == 12L, ]$recovered_confined_90 %in% TRUE), sum(gate$n == 12L)),
        sprintf("cells with an instrument failure by the 10%% rule: %s", paste(unique(paste(cells$arm, cells$n)[cells$instrument_failure_cell]), collapse = ", "))),
        file.path(out, "kit403-decision.txt"))
    if (!all(reconcile)) stop("the study table does not agree with the factor table")
    invisible(list(verdicts = verdicts, terminal = terminal, cells = cells))
}

kit403Main <- function(args) {
    stopifnot(length(args) >= 1L)
    o <- kit403ParseArgs(args[-1L])
    switch(args[[1L]], run = kit403Run(o), summarise = kit403Summarise(o), stop("the mode must be run or summarise"))
}

if (sys.nframe() == 0L && !interactive() && length(commandArgs(TRUE)) >= 1L) kit403Main(commandArgs(TRUE))
