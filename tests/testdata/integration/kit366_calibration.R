# KIT-366 (D9, VAL-860, VAL-862): calibration of "supported" (the thresholds 0.8 / 0.5 of the refit weight correlations and
# the share of the study left out) with real MOFA2. Harness only: there is no change to R/. Plan: tickets/kit/KIT-366.md.
#
# One full fit per data set is trained in process with the shipped defaults (five seeds, slow convergence), and the shipped
# `integrationSupport()` is called on it in process, once with whole batches as the unit and once with samples as the unit.
#  - batch unit: the batch share limit INTEGRATION_SUPPORT_MAX_BATCH_SHARE of the package namespace is replaced by 1 for the
#    call (`kit366WithBatchShare`: unlockBinding and assign in asNamespace("MultiScholaR"), restored with on.exit and read
#    back after every call), so the shipped picker chooses the batch unit for every layout, the 42% one included;
#  - sample unit: `aligned$batch` is NULL, as the shipped picker sees a study with no declared batch.
#  Every result row is checked: the unit and the share left out equal the design's (the share to the fraction of the layout).
#  A mismatch means the override did not take effect: the data set is written as `override_failure` and the job stops.
#
# Seeds (fixed before any run; n samples, r replicate, L the position of the layout in its n's list below):
#   noise and continuous scores  planted 366000 + r + 1000 n; null 366100 + r + 1000 n
#   batch-confined scores        366500 + r + 1000 n + 100 L
#   lifecycle                    367000 / 367100 / 367500 in place of 366000 / 366100 / 366500
#   MOFA2                        the shipped defaults (seed 20261119 and the next four)
#
# Run (through the bundle's launcher, which sets RETICULATE_PYTHON):
#   Rscript kit366_calibration.R run out=<dir> id=<job id> n=<12|24|36|200> cells=<cells> [lifecycle=true] [failing=true]
#       [worker=<replicates>] [deadline=<seconds>]
#     cells: layout/p<range>/n<range> joined by ";" (p: planted replicates, n: null replicates; a range is 1-30 or 3).
#     worker: planted replicates (n = 36, layout 1 only) also run through the managed worker (production path).
#     failing: adds one data set whose input makes the fit throw (lifecycle: proves failure is a row).
#     deadline: no data set is started after this many seconds (the rest are written as `budget_stop`).
#   Rscript kit366_calibration.R summarise in=<dir with the jobs' files> out=<dir>
# Writes kit366-factors-<id>.tsv (one row per trained factor per data set per unit), kit366-datasets-<id>.tsv,
# kit366-worker-<id>.tsv, and from `summarise` kit366-rates.tsv, kit366-cells.tsv, kit366-share.tsv, kit366-thresholds.tsv,
# kit366-grid.tsv, kit366-decision.txt.
#
# JOB MAP (written after the lifecycle run 49182718595, before the counted run). Lifecycle seconds per data set (all layouts of a
# data set trained separately): n = 12 about 78 (21 trainings), n = 36 about 149 (19 trainings), n = 200 269 (19 trainings);
# n = 24 not measured, taken as 240 (the interpolation is about 195). Job set-up (install, bundle) about 11 minutes. Projection:
# n = 12 160 data sets x 78 s = 3.5 h; n = 24 120 x 240 s = 8.0 h; n = 36 120 x 149 s = 5.0 h (+5 worker arms of 59 s); n = 200
# 7 x 269 s = 0.5 h; compute 17.0 h plus 17 jobs x 11 minutes = 3.1 h of set-up: about 20 runner-hours against the 35.7 ceiling.
# Jobs (id: n, cells; cells are layout/p<planted replicates>/n<null replicates>, the layout being its position in the list above):
#   c12-L1..L4        n = 12, "<L>/p1-30/n1-10" (one job per layout)
#   c24-L1..L3-a      n = 24, "<L>/p1-20";  c24-L1..L3-b  n = 24, "<L>/p21-30/n1-10"
#   c36-L1..L3-a      n = 36, "<L>/p1-20" (c36-L1-a also worker=1-5);  c36-L1..L3-b  n = 36, "<L>/p21-30/n1-10"
#   c200              n = 200, "1/p1-5/n1-2"
# Each job: deadline 6600 s (no data set starts later; the rest are written as budget_stop), timeout 130 minutes.

kit366Layouts <- list(
    `12` = list(list(sizes = rep(2L, 6L), label = "6x2"), list(sizes = rep(3L, 4L), label = "4x3"),
        list(sizes = rep(4L, 3L), label = "3x4"), list(sizes = c(5L, 4L, 3L), label = "5/4/3")),
    `24` = list(list(sizes = rep(6L, 4L), label = "4x6"), list(sizes = rep(8L, 3L), label = "3x8"),
        list(sizes = c(10L, 8L, 6L), label = "10/8/6")),
    `36` = list(list(sizes = rep(9L, 4L), label = "4x9"), list(sizes = rep(12L, 3L), label = "3x12"),
        list(sizes = c(15L, 12L, 9L), label = "15/12/9")),
    `200` = list(list(sizes = rep(50L, 4L), label = "4x50")))
KIT366_VIEWS <- 3L
KIT366_FEATURES <- 500L
KIT366_MINIMUM_COUNT <- 20L
KIT366_MATCH <- 0.9
KIT366_SENSITIVITY <- 0.95
KIT366_SHARE_OVERRIDE <- 1

kit366_matcher_file <- if (exists("kit366_matcher", inherits = FALSE)) kit366_matcher else {
    candidates <- c(if (requireNamespace("testthat", quietly = TRUE)) file.path(testthat::test_path("..", "testdata", "integration"), "factor_matching.R"),
        file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])), "factor_matching.R"))
    candidates[file.exists(candidates)][1L]
}
source(kit366_matcher_file, local = TRUE)

kit366Ns <- function(name) get(name, envir = asNamespace("MultiScholaR"))

# --- design ---

#' Samples, batches and groups of a layout. Two groups; within a batch the sizes differ by at most one and an odd batch
#' gives its extra sample to alternate groups from one batch to the next.
kit366Design <- function(sizes) {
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

kit366Seeds <- function(type, n, r, L, lifecycle) {
    base <- if (isTRUE(lifecycle)) 367000L else 366000L
    list(noise = as.integer(base + (if (identical(type, "null")) 100L else 0L) + r + 1000L * n),
        confined = as.integer(base + 500L + r + 1000L * n + 100L * L))
}

kit366SetSeed <- function(seed) set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")

#' The largest unit left out, as a share of the study, that the design says for a unit.
kit366ExpectedShare <- function(unit, sizes) {
    n <- sum(sizes)
    if (identical(unit, "batch")) return(max(sizes) / n)
    if (n > 24L) ceiling(n / 10) / n else 1 / n
}

#' Synthetic data of one data set: three views of 500 features, noise sd 1; `planted`: one continuous factor (standard normal
#' scores, loadings 0.5 to 1 on 10% of the features, shared over the views) and one batch-confined factor (N(0, 1) scores in
#' the first batch, zero elsewhere, loadings 0.5 to 1 on 10% of the features); `null`: noise only.
kit366Data <- function(spec, design) {
    n <- length(design$samples)
    p <- KIT366_FEATURES
    k <- round(0.1 * p)
    seeds <- kit366Seeds(spec$type, n, spec$r, spec$L, spec$lifecycle)
    planted <- identical(spec$type, "planted")
    kit366SetSeed(seeds$noise)
    continuous <- stats::rnorm(n)
    noise <- list()
    centre <- list()
    load_continuous <- list()
    for (v in seq_len(KIT366_VIEWS)) {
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
        kit366SetSeed(seeds$confined)
        first <- which(design$batch == "B1")
        confined[first] <- stats::rnorm(length(first))
        for (v in seq_len(KIT366_VIEWS)) {
            at <- sample.int(p, k)
            loading <- numeric(p)
            loading[at] <- stats::runif(k, 0.5, 1) * sample(c(-1, 1), k, TRUE)
            load_confined[[v]] <- loading
        }
    }
    raw <- list()
    explained <- c(continuous = 0, confined = 0, total = 0)
    for (v in seq_len(KIT366_VIEWS)) {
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

#' The aligned object `integrationSupport()` takes: the views scaled per feature (as the shipped alignment does under
#' `scaling = feature_zscore`), the sample table and the declared batch.
kit366Aligned <- function(data) {
    zscore <- kit366Ns("integrationZscoreRows")
    views <- lapply(data$raw, zscore)
    design <- data$design
    list(views = views, samples = data.frame(biological_sample = design$samples, group = unname(design$group[design$samples]),
        stringsAsFactors = FALSE), batch = design$batch)
}

#' A data set whose input makes the fit throw (character values).
kit366FailingData <- function(design) {
    n <- length(design$samples)
    views <- list(view1 = matrix(rep("x", KIT366_FEATURES * n), KIT366_FEATURES, n,
        dimnames = list(sprintf("view1_f%03d", seq_len(KIT366_FEATURES)), design$samples)))
    list(raw = views, planted = NULL, explained = c(continuous = NA_real_, confined = NA_real_), design = design,
        seeds = list(noise = NA_integer_, confined = NA_integer_), failing = TRUE)
}

# --- the harness override ---

#' Run `code()` with the batch share limit of the package namespace replaced by `value`; the original is restored with
#' on.exit, also after an error.
kit366WithBatchShare <- function(value, code) {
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

kit366OverrideFailure <- function(message) {
    structure(class = c("kit366_override_failure", "error", "condition"), list(message = message, call = NULL))
}

#' The shipped support check for one unit, with the per-row checks of the design.
kit366Support <- function(unit, data, aligned, fit, options, scaling, trainer) {
    ns <- asNamespace("MultiScholaR")
    name <- "INTEGRATION_SUPPORT_MAX_BATCH_SHARE"
    before <- get(name, envir = ns)
    if (identical(unit, "sample")) aligned$batch <- NULL
    inside <- NA_real_
    samples <- rownames(fit$factors)
    run <- function() {
        inside <<- get(name, envir = ns)
        groups <- aligned$samples$group[match(samples, aligned$samples$biological_sample)]
        plan <- kit366Ns("integrationLeaveOutUnits")(samples, aligned$batch, groups)
        support <- kit366Ns("integrationSupport")(aligned, fit, trainer, options, scaling, TRUE)
        list(plan = plan, support = support)
    }
    started <- proc.time()[["elapsed"]]
    res <- if (identical(unit, "batch")) kit366WithBatchShare(KIT366_SHARE_OVERRIDE, run) else run()
    seconds <- proc.time()[["elapsed"]] - started
    after <- get(name, envir = ns)
    got <- max(lengths(res$plan$units)) / length(samples)
    expected <- kit366ExpectedShare(unit, data$design$sizes)
    problems <- c(
        if (!identical(after, before)) "the batch share limit was not restored",
        if (identical(unit, "batch") && !identical(inside, KIT366_SHARE_OVERRIDE)) "the batch share override was not in force",
        if (!identical(res$plan$unit, unit)) sprintf("the picker chose the %s unit, not %s", res$plan$unit, unit),
        if (is.null(res$support) || !identical(res$support$unit, unit)) "the support check used another unit",
        if (!isTRUE(all.equal(got, expected))) sprintf("share left out %.4f, design %.4f", got, expected),
        if (!is.null(res$support) && res$support$refits + res$support$failed != length(res$plan$units)) "refits do not equal units")
    if (length(problems)) stop(kit366OverrideFailure(paste(problems, collapse = "; ")))
    list(support = res$support, share = got, seconds = seconds, limit_before = before, limit_inside = inside, limit_after = after)
}

# --- one data set ---

kit366Columns <- c("dataset_id", "lifecycle", "type", "n", "layout", "layout_label", "r", "status", "message", "seed_noise",
    "seed_confined", "var_continuous", "var_confined", "factors_trained", "iterations", "recovered_continuous_90",
    "recovered_confined_90", "recovered_continuous_95", "recovered_confined_95", "fit_seconds", "batch_seconds",
    "sample_seconds", "total_seconds", "batch_refits_failed", "sample_refits_failed", "limit_before", "limit_inside",
    "limit_after")

kit366DatasetRow <- function(spec, id, status, message = "", values = list()) {
    row <- stats::setNames(rep(list(NA), length(kit366Columns)), kit366Columns)
    row$dataset_id <- id
    row$lifecycle <- isTRUE(spec$lifecycle)
    row$type <- spec$type
    row$n <- spec$n
    row$layout <- spec$L
    row$layout_label <- kit366Layouts[[as.character(spec$n)]][[spec$L]]$label
    row$r <- spec$r
    row$status <- status
    row$message <- gsub("[\t\r\n]+", " ", message)
    for (name in names(values)) row[[name]] <- values[[name]]
    as.data.frame(row, stringsAsFactors = FALSE)
}

kit366DatasetId <- function(spec) {
    sprintf("%sn%d-L%d-%s-r%02d", if (isTRUE(spec$lifecycle)) "lc-" else "", spec$n, spec$L, spec$type, spec$r)
}

kit366Dataset <- function(spec, ctx) {
    id <- kit366DatasetId(spec)
    layout <- kit366Layouts[[as.character(spec$n)]][[spec$L]]
    design <- kit366Design(layout$sizes)
    started <- proc.time()[["elapsed"]]
    data <- if (isTRUE(spec$failing)) kit366FailingData(design) else kit366Data(spec, design)
    defaults <- lapply(kit366Ns("integrationMofaParameterSpec")(), function(entry) entry$default)
    options <- kit366Ns("integrationMofaOptions")(defaults)
    scaling <- defaults$scaling
    trainer <- kit366Ns("integrationTrainMofa")
    aligned <- if (isTRUE(spec$failing)) list(views = data$raw, samples = NULL, batch = NULL) else kit366Aligned(data)
    # the full model: the declared seed and the next four (as `integrationModelFromAligned` does)
    fit <- trainer(aligned$views, options)
    for (seed in options$seed + seq_len(defaults$training_seeds - 1L)) {
        trainer(aligned$views, utils::modifyList(options, list(seed = as.integer(seed), factors_only = TRUE)))
    }
    fit_seconds <- proc.time()[["elapsed"]] - started
    trained <- as.matrix(fit$factors)
    classes <- list()
    recovered <- list()
    abs_r <- list(continuous = rep(NA_real_, ncol(trained)), confined = rep(NA_real_, ncol(trained)))
    for (cut in c("90", "95")) {
        threshold <- if (identical(cut, "90")) KIT366_MATCH else KIT366_SENSITIVITY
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
        klass <- unname(owner[colnames(trained)])
        klass[is.na(klass)] <- "unplanted"
        classes[[cut]] <- klass
        recovered[[cut]] <- stats::setNames(mt$matched[match(c("continuous", "confined"), mt$score)], c("continuous", "confined"))
        if (identical(cut, "90")) {
            abs_r$continuous <- unname(matched$r["continuous", colnames(trained)])
            abs_r$confined <- unname(matched$r["confined", colnames(trained)])
        }
    }
    units <- list()
    for (unit in c("batch", "sample")) units[[unit]] <- kit366Support(unit, data, aligned, fit, options, scaling, trainer)
    factors <- do.call(rbind, lapply(names(units), function(unit) {
        u <- units[[unit]]
        table <- u$support$table
        at <- match(table$factor, colnames(trained))
        median_r <- table$median_correlation
        lowest <- table$lowest_correlation
        data.frame(dataset_id = id, lifecycle = isTRUE(spec$lifecycle), type = spec$type, n = spec$n, layout = spec$L,
            layout_label = layout$label, r = spec$r, unit = unit, share_left_out = u$share, refits = table$refits,
            refits_failed = u$support$failed, factor = table$factor, class90 = classes[["90"]][at], class95 = classes[["95"]][at],
            abs_r_continuous = abs_r$continuous[at], abs_r_confined = abs_r$confined[at], status = table$status,
            status_corr_only = ifelse(is.na(lowest), "not_assessed",
                ifelse(lowest < kit366Ns("INTEGRATION_SUPPORT_MIN_LOWEST") | median_r < kit366Ns("INTEGRATION_SUPPORT_MIN_MEDIAN"),
                    "not_supported", "supported")),
            reason = table$reason, median_correlation = median_r, lowest_correlation = lowest,
            largest_sample_share = table$largest_sample_share, largest_sample_limit = table$largest_sample_limit,
            var_continuous = data$explained[["continuous"]], var_confined = data$explained[["confined"]],
            stringsAsFactors = FALSE)
    }))
    total <- proc.time()[["elapsed"]] - started
    row <- kit366DatasetRow(spec, id, "ok", values = list(seed_noise = data$seeds$noise, seed_confined = data$seeds$confined,
        var_continuous = data$explained[["continuous"]], var_confined = data$explained[["confined"]],
        factors_trained = ncol(trained), iterations = as.integer(fit$iterations),
        recovered_continuous_90 = recovered[["90"]][["continuous"]], recovered_confined_90 = recovered[["90"]][["confined"]],
        recovered_continuous_95 = recovered[["95"]][["continuous"]], recovered_confined_95 = recovered[["95"]][["confined"]],
        fit_seconds = round(fit_seconds, 1), batch_seconds = round(units$batch$seconds, 1),
        sample_seconds = round(units$sample$seconds, 1), total_seconds = round(total, 1),
        batch_refits_failed = units$batch$support$failed, sample_refits_failed = units$sample$support$failed,
        limit_before = units$batch$limit_before, limit_inside = units$batch$limit_inside, limit_after = units$batch$limit_after))
    worker <- NULL
    if (isTRUE(spec$worker)) {
        worker <- tryCatch(kit366WorkerArm(data, units$batch$support$table, id, ctx$out), error = function(e) {
            data.frame(dataset_id = id, factor = NA_character_, status_in_process = NA_character_, status_worker = NA_character_,
                reason_in_process = NA_character_, reason_worker = NA_character_, median_in_process = NA_real_,
                median_worker = NA_real_, worker_unit = NA_character_, worker_seconds = NA_real_, equal = NA,
                message = gsub("[\t\r\n]+", " ", conditionMessage(e)), stringsAsFactors = FALSE)
        })
    }
    list(dataset = row, factors = factors, worker = worker)
}

# --- the production-path arm: the same data set through the managed worker, as kit349_worker_run.R does ---

kit366WorkerArm <- function(data, in_process, id, out) {
    g <- kit366Ns
    design <- data$design
    root <- file.path(out, "work", id)
    omics <- c(proteomics = "view1", lipidomics = "view2", metabolomics = "view3")
    views <- c(proteomics = "proteomics", lipidomics = "lipidomics_LCMS_Pos", metabolomics = "metabolomics_GCMS")
    dirs <- character()
    for (omic in names(omics)) {
        values <- data$raw[[omics[[omic]]]]
        runs <- sprintf("%s%03d", substr(omic, 1L, 1L), seq_len(ncol(values)))
        ids <- rownames(values)
        colnames(values) <- runs
        view <- views[[omic]]
        matrices <- stats::setNames(list(data.frame(feature_id = ids, values, check.names = FALSE, stringsAsFactors = FALSE)), view)
        features <- stats::setNames(list(data.frame(feature_id = ids, display_name = tolower(ids), stringsAsFactors = FALSE)), view)
        samples <- data.frame(Run = runs, group = unname(design$group[design$samples]), replicates = 1L,
            tech_rep_group = design$samples, batch = unname(design$batch[design$samples]), stringsAsFactors = FALSE)
        manifest <- list(omic_type = omic, workflow = "TEST", matrix_role = "normalised", scale = "log2", correction = NULL,
            source_state = list(name = "kit366-worker-arm", synthetic = TRUE), sample_id_column = "Run", group_column = "group",
            technical_replicate_column = "tech_rep_group", biological_sample_column = "tech_rep_group")
        dir <- file.path(root, "inputs", omic)
        g("writeIntegrationInput")(dir, manifest, samples, matrices, features)
        dirs <- c(dirs, dir)
    }
    manager <- g("newIntegrationStateOwner")(file.path(root, "project"))
    g("importIntegrationInputs")(manager, dirs)
    app_dir <- file.path(root, "application")
    dir.create(app_dir, recursive = TRUE)
    application <- g("WorkflowExecutionApplication")$new()
    application$config <- g("workflowProcessApplicationConfig")(app_dir, diagnostic = FALSE, port = 0L)
    application$pid <- Sys.getpid()
    stopifnot(g("checkWorkflowApplication")(application))
    deadline <- g("workflowActionWorkerDeadline")(g("INTEGRATION_MODEL_OPERATION"), application$config$policy)
    owner <- g("newWorkflowExecutionController")(manager, application)
    on.exit(g("closeWorkflowExecutionController")(owner), add = TRUE)
    defaults <- lapply(g("integrationMofaParameterSpec")(), function(entry) entry$default)
    checked <- g("integrationModelPrecheck")(manager, list(features_per_view = defaults$features_per_view,
        convergence_mode = defaults$convergence_mode, maxiter = defaults$maxiter, training_seeds = defaults$training_seeds,
        support_check = TRUE), g("integrationMofaCapability"))
    started <- proc.time()[["elapsed"]]
    g("runWorkflowAction")(g("INTEGRATION_MODEL_OPERATION"), list(state = checked$source), checked$request, owner)
    paths <- owner$job$paths
    repeat {
        done <- g("pollWorkflowAction")(owner)
        if (!done$status %in% c("admitting", "running")) break
        if (proc.time()[["elapsed"]] - started > deadline + 600) stop("the step outlived its deadline by 600 s without ending")
        Sys.sleep(1)
    }
    wall <- proc.time()[["elapsed"]] - started
    handoff <- readRDS(file.path(paths$request_dir, "worker-result.rds"))
    find_reference <- function(x) {
        if (!is.list(x)) return(NULL)
        if (!is.null(x$reference) && g("isSavedWorkflowReference")(x$reference)) return(x$reference)
        for (item in x) {
            found <- find_reference(item)
            if (!is.null(found)) return(found)
        }
        NULL
    }
    value <- g("hydrateSavedWorkflowEntity")(manager$.context$store, find_reference(handoff))$value
    table <- value$support$table
    at <- match(in_process$factor, table$factor)
    data.frame(dataset_id = id, factor = in_process$factor, status_in_process = in_process$status,
        status_worker = table$status[at], reason_in_process = in_process$reason, reason_worker = table$reason[at],
        median_in_process = in_process$median_correlation, median_worker = table$median_correlation[at],
        worker_unit = value$support$unit, worker_seconds = round(wall, 1),
        equal = in_process$status == table$status[at] & in_process$reason == table$reason[at] & identical(value$support$unit, "batch"),
        message = "", stringsAsFactors = FALSE)
}

# --- the run ---

kit366ParseArgs <- function(args) {
    at <- regexpr("=", args, fixed = TRUE)
    stats::setNames(as.list(substring(args, at + 1L)), substr(args, 1L, at - 1L))
}

kit366ParseRange <- function(x) {
    unlist(lapply(strsplit(x, ",", fixed = TRUE)[[1L]], function(part) {
        if (grepl("-", part, fixed = TRUE)) {
            b <- as.integer(strsplit(part, "-", fixed = TRUE)[[1L]])
            seq.int(b[[1L]], b[[2L]])
        } else as.integer(part)
    }))
}

#' Data set specifications of a job: cells "layout/p1-30/n1-10;layout/..." for a given n.
kit366Specs <- function(n, cells, lifecycle, worker, failing) {
    specs <- list()
    for (cell in strsplit(cells, ";", fixed = TRUE)[[1L]]) {
        parts <- strsplit(cell, "/", fixed = TRUE)[[1L]]
        L <- as.integer(parts[[1L]])
        for (part in parts[-1L]) {
            type <- if (startsWith(part, "p")) "planted" else "null"
            for (r in kit366ParseRange(substring(part, 2L))) {
                specs[[length(specs) + 1L]] <- list(n = n, L = L, type = type, r = r, lifecycle = lifecycle,
                    worker = identical(type, "planted") && n == 36L && L == 1L && r %in% worker, failing = FALSE)
            }
        }
    }
    if (failing) specs[[length(specs) + 1L]] <- list(n = n, L = 2L, type = "planted", r = 99L, lifecycle = lifecycle,
        worker = FALSE, failing = TRUE)
    specs
}

kit366Append <- function(table, path) {
    if (is.null(table) || !nrow(table)) return(invisible(NULL))
    exists <- file.exists(path)
    utils::write.table(table, path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = !exists, append = exists)
}

kit366Run <- function(o) {
    suppressPackageStartupMessages(library(MultiScholaR))
    out <- o$out
    dir.create(out, recursive = TRUE, showWarnings = FALSE)
    out <- normalizePath(out, winslash = "/")
    id <- o$id
    n <- as.integer(o$n)
    lifecycle <- identical(o$lifecycle, "true")
    worker <- if (!is.null(o$worker) && nzchar(o$worker)) kit366ParseRange(o$worker) else integer()
    deadline <- if (!is.null(o$deadline)) as.numeric(o$deadline) else Inf
    specs <- kit366Specs(n, o$cells, lifecycle, worker, identical(o$failing, "true"))
    ctx <- list(out = out)
    writeLines(c(sprintf("job %s n %d lifecycle %s data sets %d", id, n, lifecycle, length(specs)),
        sprintf("MultiScholaR %s", as.character(utils::packageVersion("MultiScholaR"))),
        sprintf("INTEGRATION_SUPPORT_MAX_BATCH_SHARE shipped value %s", format(kit366Ns("INTEGRATION_SUPPORT_MAX_BATCH_SHARE"))),
        sprintf("RETICULATE_PYTHON %s", Sys.getenv("RETICULATE_PYTHON")),
        utils::capture.output(print(kit366Ns("integrationMofaVersions")()))), file.path(out, sprintf("kit366-job-%s.txt", id)))
    paths <- list(factors = file.path(out, sprintf("kit366-factors-%s.tsv", id)),
        datasets = file.path(out, sprintf("kit366-datasets-%s.tsv", id)), worker = file.path(out, sprintf("kit366-worker-%s.tsv", id)))
    started <- proc.time()[["elapsed"]]
    stopped <- FALSE
    for (spec in specs) {
        id_set <- if (isTRUE(spec$failing)) sprintf("%sn%d-failing", if (lifecycle) "lc-" else "", n) else kit366DatasetId(spec)
        if (proc.time()[["elapsed"]] - started > deadline) {
            kit366Append(kit366DatasetRow(spec, id_set, "budget_stop", "not started: the job deadline passed"), paths$datasets)
            stopped <- TRUE
            next
        }
        result <- tryCatch(kit366Dataset(spec, ctx),
            kit366_override_failure = function(e) {
                kit366Append(kit366DatasetRow(spec, id_set, "override_failure", conditionMessage(e)), paths$datasets)
                stop(e)
            },
            error = function(e) {
                message("INSTRUMENT FAILURE ", id_set, ": ", conditionMessage(e))
                list(dataset = kit366DatasetRow(spec, id_set, "instrument_failure", conditionMessage(e),
                    list(total_seconds = round(proc.time()[["elapsed"]] - started, 1))), factors = NULL, worker = NULL)
            })
        kit366Append(result$dataset, paths$datasets)
        kit366Append(result$factors, paths$factors)
        kit366Append(result$worker, paths$worker)
        message(sprintf("%s: %s, %.1f s (job %.0f s)", id_set, result$dataset$status, result$dataset$total_seconds,
            proc.time()[["elapsed"]] - started))
    }
    if (stopped) quit(save = "no", status = 3L)
    invisible(NULL)
}

# --- summary and decision (reads the jobs' files; no model is trained) ---

#' A rate with its Clopper-Pearson 95% interval and the cell verdict: `clearly_fails` only when the interval lies on the wrong
#' side of the limit (P_C: upper < 0.90; P_U: lower > 0.20; P_B: lower > 0.10), `meets` when the point value is on the right
#' side, otherwise `unresolved`; `too_small` below the minimum count.
kit366RateVerdict <- function(k, m, kind, minimum = KIT366_MINIMUM_COUNT) {
    interval <- if (m > 0L) as.numeric(stats::binom.test(k, m)$conf.int) else c(NA_real_, NA_real_)
    value <- if (m > 0L) k / m else NA_real_
    verdict <- if (m < minimum) "too_small" else switch(kind,
        P_C = if (interval[[2L]] < 0.9) "clearly_fails" else if (value >= 0.9) "meets" else "unresolved",
        P_U = if (interval[[1L]] > 0.2) "clearly_fails" else if (value <= 0.2) "meets" else "unresolved",
        P_B = if (interval[[1L]] > 0.1) "clearly_fails" else if (value <= 0.1) "meets" else "unresolved",
        stop("kind must be P_C, P_B or P_U"))
    data.frame(k = k, m = m, value = value, lower = interval[[1L]], upper = interval[[2L]], verdict = verdict,
        stringsAsFactors = FALSE)
}

kit366RateClasses <- c(P_C = "continuous", P_B = "confined", P_U = "unplanted")

#' One row per cell (n, layout, unit) and rate. A factor with status `not_assessed` is left out of every rate.
kit366Rates <- function(factors, status_col = "status", class_col = "class90", reading = "full_status_match90") {
    cells <- unique(factors[c("n", "layout", "unit")])
    rows <- list()
    for (i in seq_len(nrow(cells))) {
        f <- factors[factors$n == cells$n[[i]] & factors$layout == cells$layout[[i]] & factors$unit == cells$unit[[i]], , drop = FALSE]
        for (rate in names(kit366RateClasses)) {
            keep <- f[[class_col]] == kit366RateClasses[[rate]] & f[[status_col]] != "not_assessed"
            v <- kit366RateVerdict(sum(f[[status_col]][keep] == "supported"), sum(keep), rate)
            rows[[length(rows) + 1L]] <- cbind(data.frame(n = cells$n[[i]], layout = cells$layout[[i]], unit = cells$unit[[i]],
                rate = rate, reading = reading, stringsAsFactors = FALSE), v)
        }
    }
    do.call(rbind, rows)
}

#' Per cell: data sets, recovery of the planted scores, not-assessed factors; `valid` is FALSE when recovery of the continuous
#' score is under 70% or more than 10% of the factors are not assessed.
kit366CellInfo <- function(factors, datasets) {
    ok <- datasets[datasets$status == "ok", , drop = FALSE]
    cells <- unique(factors[c("n", "layout", "unit")])
    rows <- lapply(seq_len(nrow(cells)), function(i) {
        n <- cells$n[[i]]
        L <- cells$layout[[i]]
        unit <- cells$unit[[i]]
        d <- datasets[datasets$n == n & datasets$layout == L, , drop = FALSE]
        o <- ok[ok$n == n & ok$layout == L, , drop = FALSE]
        f <- factors[factors$n == n & factors$layout == L & factors$unit == unit, , drop = FALSE]
        planted <- o[o$type == "planted", , drop = FALSE]
        recovery <- if (nrow(planted)) mean(planted$recovered_continuous_90 %in% TRUE) else NA_real_
        not_assessed <- sum(f$status == "not_assessed")
        data.frame(n = n, layout = L, unit = unit, datasets = nrow(d), ok = nrow(o),
            planted_ok = nrow(planted), null_ok = sum(o$type == "null"),
            instrument_failure = sum(d$status == "instrument_failure"), budget_stop = sum(d$status == "budget_stop"),
            refits_failed_datasets = sum((if (identical(unit, "batch")) o$batch_refits_failed else o$sample_refits_failed) > 0),
            recovery_continuous = recovery,
            recovery_confined = if (nrow(planted)) mean(planted$recovered_confined_90 %in% TRUE) else NA_real_,
            factors = nrow(f), not_assessed = not_assessed,
            not_assessed_fraction = if (nrow(f)) not_assessed / nrow(f) else NA_real_,
            valid = isTRUE(recovery >= 0.7) && isTRUE(not_assessed / max(nrow(f), 1L) <= 0.1), stringsAsFactors = FALSE)
    })
    do.call(rbind, rows)
}

#' The verdict of a layout for the share rule from its P_C and P_B verdicts: `clearly_fails` when either rate clearly fails,
#' `too_small` when either is below its minimum count (or the cell is not valid), `meets` when both meet, else `unresolved`.
kit366LayoutVerdict <- function(p_c, p_b, valid = TRUE) {
    if (!isTRUE(valid)) return("too_small")
    both <- c(p_c, p_b)
    if (any(both == "clearly_fails")) "clearly_fails" else if (any(both == "too_small")) "too_small" else
        if (all(both == "meets")) "meets" else "unresolved"
}

#' The case of the share rule from the verdicts of the 17%, 25%, 33% and 42% layouts at n = 12 (named "17", "25", "33", "42").
#' @return `list(case, proposed, proposed_from_25)`: the case 1 to 6; for case 3 the largest tested share for which it and every
#'   smaller tested share meet (`proposed`, the literal reading), and the same counted from 25% (`proposed_from_25`, for when
#'   17% does not meet); for case 4 the candidate "17".
kit366ShareCase <- function(v) {
    shares <- c("17", "25", "33", "42")
    stopifnot(setequal(names(v), shares))
    v <- v[shares]
    out <- function(case, proposed = NA_character_, from_25 = NA_character_) list(case = case, proposed = proposed, proposed_from_25 = from_25)
    if (identical(unname(v[["25"]]), "meets")) {
        if (identical(unname(v[["33"]]), "clearly_fails")) return(out(1L))
        if (identical(unname(v[["33"]]), "unresolved")) return(out(2L))
        if (identical(unname(v[["33"]]), "meets")) {
            run <- function(from) {
                at <- from
                while (at < length(shares) && identical(unname(v[[at + 1L]]), "meets")) at <- at + 1L
                if (identical(unname(v[[from]]), "meets")) shares[[at]] else NA_character_
            }
            return(out(3L, run(1L), run(2L)))
        }
        return(out(6L))
    }
    if (identical(unname(v[["25"]]), "clearly_fails") && identical(unname(v[["17"]]), "meets")) return(out(4L, "17"))
    if (all(v == "clearly_fails")) return(out(5L))
    out(6L)
}

#' The status of each factor under another pair of thresholds, from the stored refit correlations (the single-sample flag
#' as recorded).
kit366GridStatus <- function(f, median_min, lowest_min) {
    unstable <- !is.na(f$lowest_correlation) & (f$lowest_correlation < lowest_min | f$median_correlation < median_min)
    single <- !is.na(f$largest_sample_share) & !is.na(f$largest_sample_limit) & f$largest_sample_share > f$largest_sample_limit
    ifelse(is.na(f$lowest_correlation), "not_assessed", ifelse(unstable | single, "not_supported", "supported"))
}

#' The six cells that decide the thresholds: the 25% batch layout at n = 12, 24, 36 and the sample unit of the same layouts.
kit366DecidingCells <- data.frame(n = c(12L, 24L, 36L, 12L, 24L, 36L), layout = c(2L, 1L, 1L, 2L, 1L, 1L),
    unit = rep(c("batch", "sample"), each = 3L), stringsAsFactors = FALSE)

kit366Pick <- function(table, cells) {
    keep <- paste(table$n, table$layout, table$unit) %in% paste(cells$n, cells$layout, cells$unit)
    table[keep, , drop = FALSE]
}

#' The threshold rule on the six deciding cells (P_C and P_U only).
#' @return `list(outcome, cells)`; outcome `stands`, `candidate_grid` (a cell clearly fails) or `inconclusive` (no clear
#'   failure, but a cell is below a minimum count, has too many unassessed factors or too little recovery).
kit366Thresholds <- function(factors, datasets, status_col = "status") {
    rates <- kit366Pick(kit366Rates(kit366Pick(factors, kit366DecidingCells), status_col), kit366DecidingCells)
    info <- kit366Pick(kit366CellInfo(kit366Pick(factors, kit366DecidingCells), datasets), kit366DecidingCells)
    rates <- rates[rates$rate %in% c("P_C", "P_U"), , drop = FALSE]
    key <- function(t) paste(t$n, t$layout, t$unit)
    rates$valid <- info$valid[match(key(rates), key(info))]
    fails <- any(rates$verdict == "clearly_fails" & rates$valid %in% TRUE)
    unknown <- nrow(rates) < 12L || any(rates$verdict == "too_small") || any(!rates$valid %in% TRUE)
    list(outcome = if (fails) "candidate_grid" else if (unknown) "inconclusive" else "stands", cells = rates)
}

#' Every pair of the grid on the stored correlations; `margin` is the smaller of the margins of the weaker rate over the six
#' cells (P_C point value less 0.90; 0.20 less the P_U point value).
kit366Grid <- function(factors, datasets) {
    six <- kit366Pick(factors, kit366DecidingCells)
    rows <- list()
    for (median_min in c(0.7, 0.8, 0.9)) for (lowest_min in c(0.3, 0.5, 0.7)) {
        six$status <- kit366GridStatus(six, median_min, lowest_min)
        t <- kit366Thresholds(six, datasets)
        cells <- t$cells
        margin <- suppressWarnings(min(ifelse(cells$rate == "P_C", cells$value - 0.9, 0.2 - cells$value), na.rm = TRUE))
        rows[[length(rows) + 1L]] <- data.frame(median_min = median_min, lowest_min = lowest_min, outcome = t$outcome,
            no_clear_failure = t$outcome != "candidate_grid", margin = margin, stringsAsFactors = FALSE)
    }
    do.call(rbind, rows)
}

kit366Summarise <- function(o) {
    read <- function(prefix) {
        files <- list.files(o$`in`, pattern = sprintf("^kit366-%s-.*[.]tsv$", prefix), recursive = TRUE, full.names = TRUE)
        if (!length(files)) return(NULL)
        do.call(rbind, lapply(files, utils::read.delim, stringsAsFactors = FALSE, na.strings = "NA", quote = ""))
    }
    factors <- read("factors")
    datasets <- read("datasets")
    stopifnot(!is.null(factors), !is.null(datasets))
    factors <- factors[!factors$lifecycle %in% TRUE, , drop = FALSE]
    datasets <- datasets[!datasets$lifecycle %in% TRUE, , drop = FALSE]
    out <- o$out
    dir.create(out, recursive = TRUE, showWarnings = FALSE)
    put <- function(table, name) utils::write.table(table, file.path(out, name), sep = "\t", quote = FALSE, row.names = FALSE)
    rates <- rbind(kit366Rates(factors),
        kit366Rates(factors, "status_corr_only", reading = "correlation_only_match90"),
        kit366Rates(factors, "status", "class95", reading = "full_status_match95"))
    info <- kit366CellInfo(factors, datasets)
    put(rates, "kit366-rates.tsv")
    put(info, "kit366-cells.tsv")
    # share rule at n = 12, batch unit
    deciding <- rates[rates$reading == "full_status_match90" & rates$unit == "batch", , drop = FALSE]
    verdicts <- function(n, layouts) vapply(layouts, function(L) {
        r <- function(rate) deciding$verdict[deciding$n == n & deciding$layout == L & deciding$rate == rate]
        valid <- info$valid[info$n == n & info$layout == L & info$unit == "batch"]
        if (!length(r("P_C")) || !length(valid)) return("too_small")
        kit366LayoutVerdict(r("P_C"), r("P_B"), valid)
    }, character(1))
    v12 <- stats::setNames(verdicts(12L, 1:4), c("17", "25", "33", "42"))
    share <- kit366ShareCase(v12)
    share_table <- rbind(data.frame(n = 12L, layout = 1:4, share = c("17", "25", "33", "42"), verdict = unname(v12)),
        data.frame(n = c(24L, 36L), layout = 1L, share = "25", verdict = c(verdicts(24L, 1L), verdicts(36L, 1L))))
    put(share_table, "kit366-share.tsv")
    thresholds <- kit366Thresholds(factors, datasets)
    put(thresholds$cells, "kit366-thresholds.tsv")
    grid <- kit366Grid(factors, datasets)
    put(grid, "kit366-grid.tsv")
    candidates <- grid[grid$no_clear_failure, , drop = FALSE]
    best <- if (nrow(candidates)) candidates[which.max(candidates$margin), , drop = FALSE]
    terminal <- if (share$case %in% c(3L, 4L, 5L) && identical(thresholds$outcome, "candidate_grid")) "Both"
    else if (share$case %in% c(3L, 4L, 5L)) "Share candidate"
    else if (identical(thresholds$outcome, "candidate_grid")) "Thresholds candidate"
    else if (share$case == 6L || identical(thresholds$outcome, "inconclusive")) "Inconclusive"
    else "Confirmed"
    writeLines(c(sprintf("share rule case %d (proposed %s; counted from 25%% %s)", share$case, share$proposed, share$proposed_from_25),
        sprintf("threshold rule %s", thresholds$outcome),
        if (!is.null(best) && identical(thresholds$outcome, "candidate_grid")) sprintf("grid candidate median %.1f lowest %.1f (margin %.3f; needs fresh seeds)",
            best$median_min, best$lowest_min, best$margin),
        sprintf("terminal outcome from the rules: %s (the results audit decides)", terminal),
        sprintf("data sets %d, instrument failures %d, budget stops %d", nrow(datasets), sum(datasets$status == "instrument_failure"),
            sum(datasets$status == "budget_stop"))), file.path(out, "kit366-decision.txt"))
    invisible(list(share = share, thresholds = thresholds, grid = grid))
}

kit366Main <- function(args) {
    stopifnot(length(args) >= 1L)
    o <- kit366ParseArgs(args[-1L])
    switch(args[[1L]], run = kit366Run(o), summarise = kit366Summarise(o), stop("the mode must be run or summarise"))
}

if (sys.nframe() == 0L && !interactive() && length(commandArgs(TRUE)) >= 1L) kit366Main(commandArgs(TRUE))
