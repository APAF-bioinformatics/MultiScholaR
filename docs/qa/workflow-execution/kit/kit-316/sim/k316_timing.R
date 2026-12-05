# KIT-316 section 5.2, timing: wall time and peak memory of every diagnostic and of the whole shuffle request with two
# variants (a declared batch; K-40) on generated normal data of three sizes:
#   1,000 features by 12 samples and 20,000 by 100, with the 200 row shuffles of the estimate;
#   20,000 by 500 with 20 shuffles: its shuffle rows are reported as "scaled by 10" (10 x the seconds of the 20-shuffle
#   estimate plus the unscaled rest), not as a measurement of the full size.
#   Rscript docs/qa/workflow-execution/kit/kit-316/sim/k316_timing.R <out dir> [sizes = small,medium,large]
# The size `grid` (implementation audit I-05; not among the default sizes) times the two-variant shuffle request alone,
# without its deadline, on fourteen shapes: complete features x samples squared of 1e7, 2e7, 3e7 and 5e7 at 24, 48 and
# 100 samples, and 20,000 and 60,000 features at 12 samples (sizes 2.9e6 and 8.6e6). It is what the automatic size
# limit (`RUV_DIAGNOSTICS_AUTO_SIZE`) is lowered by: the request must end inside the 300 s of its deadline.
# From the repository root with the package loadable. Writes <out dir>/k316-timing.tsv: size, features, samples,
# shuffles, step, seconds, peak_mb, status, note. Peak memory is R's own (gc: the maximum used since the reset before
# the step, the data included). A step that exceeds 1,500 s is stopped and recorded as such. The data: two groups of
# equal size, a declared batch crossing them (each group split in two halves), one factor of strength 3 unrelated to
# both, no missing value, 20 % of the features with a group effect, 50 controls among the others. No diagnostic value is
# written: seconds, megabytes and statuses only.
args <- commandArgs(TRUE)
if (length(args) < 1L) stop("usage: Rscript k316_timing.R <out dir> [sizes = small,medium,large]")
out_dir <- args[[1L]]
sizes_wanted <- if (length(args) > 1L) strsplit(args[[2L]], ",", fixed = TRUE)[[1L]] else c("small", "medium", "large")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
suppressMessages(pkgload::load_all(".", quiet = TRUE))
logger::log_threshold(logger::FATAL)
`%||%` <- function(a, b) if (is.null(a)) b else a
sizes <- list(small = list(features = 1000L, samples = 12L, shuffles = 200L), medium = list(features = 20000L, samples = 100L, shuffles = 200L),
    large = list(features = 20000L, samples = 500L, shuffles = 20L))
grid <- rbind(expand.grid(samples = c(24L, 48L, 100L), size = c(1e7, 2e7, 3e7, 5e7)), data.frame(samples = 12L, size = c(20000, 60000) * 144))
for (i in seq_len(nrow(grid))) {
    sizes[[sprintf("grid_n%d_%s", grid$samples[[i]], format(grid$size[[i]], scientific = TRUE, digits = 2L))]] <-
        list(features = as.integer(floor(grid$size[[i]] / grid$samples[[i]]^2)), samples = grid$samples[[i]], shuffles = 200L, request_only = TRUE)
}
if ("grid" %in% sizes_wanted) sizes_wanted <- c(setdiff(sizes_wanted, "grid"), grep("^grid_", names(sizes), value = TRUE))
stopifnot(all(sizes_wanted %in% names(sizes)))
LIMIT <- 1500
rows <- list()
record <- function(size, step, seconds, peak_mb, status, note = "") {
    s <- sizes[[size]]
    rows[[length(rows) + 1L]] <<- data.frame(size = size, features = s$features, samples = s$samples, shuffles = s$shuffles, step = step,
        seconds = round(seconds, 3), peak_mb = round(peak_mb, 1), status = status, note = gsub("[\t\r\n]+", " ", note), stringsAsFactors = FALSE)
    utils::write.table(do.call(rbind, rows), file.path(out_dir, "k316-timing.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    cat(sprintf("%s %-28s %9.2f s %8.0f MB %s %s\n", size, step, seconds, peak_mb, status, note))
}
# One step under the limit: its value (NULL when it failed or was stopped), recorded.
timed <- function(size, step, compute) {
    invisible(gc(reset = TRUE, full = TRUE))
    started <- proc.time()[["elapsed"]]
    value <- tryCatch({
        setTimeLimit(elapsed = LIMIT, transient = TRUE)
        compute()
    }, error = function(e) e)
    setTimeLimit(elapsed = Inf, transient = FALSE)
    seconds <- proc.time()[["elapsed"]] - started
    used <- gc(full = FALSE)
    peak <- sum(used[, ncol(used)])
    if (inherits(value, "error")) {
        stopped <- grepl("time limit", conditionMessage(value), fixed = TRUE)
        record(size, step, seconds, peak, if (stopped) "stopped at the limit" else "error", conditionMessage(value))
        return(NULL)
    }
    status <- if (is.list(value) && is.character(value$status)) value$status[[1L]] else "ok"
    record(size, step, seconds, peak, status)
    value
}
generate <- function(size) {
    s <- sizes[[size]]
    set.seed(20261205L + s$features + s$samples)
    n <- s$samples; m <- s$features
    group <- rep(c("A", "B"), each = n / 2L)
    batch <- rep(rep(c("d1", "d2"), each = n / 4L), 2L)
    scale1 <- function(v) { v <- v - mean(v); v / stats::sd(v) }
    factor_scores <- scale1(stats::lm.fit(stats::model.matrix(~ group + batch), stats::rnorm(n))$residuals)
    variance <- 4 * 0.25^2 / stats::rchisq(m, 4)
    tau <- sqrt(3 * 4 * 0.25^2 / stats::qchisq(0.5, 4))
    effect <- numeric(m); effect[sample.int(m, round(0.2 * m))] <- 1
    values <- matrix(stats::rnorm(m, 22, 2), m, n) + outer(effect, as.numeric(group == "B")) + outer(stats::rnorm(m, 0, tau), factor_scores) +
        outer(stats::rnorm(m, 0, tau), scale1(batch == "d2")) + matrix(stats::rnorm(m * n), m, n) * sqrt(variance)
    dimnames(values) <- list(sprintf("f%05d", seq_len(m)), sprintf("run_%03d", seq_len(n)))
    design <- data.frame(Run = colnames(values), group = group, batch = batch, stringsAsFactors = FALSE)
    list(values = values, design = design, group = group, batch = batch, controls = sample(rownames(values)[effect == 0], 50L))
}
for (size in sizes_wanted) {
    s <- sizes[[size]]
    d <- generate(size)
    scaled <- ruvDiagnosticScale(d$values, "log2_median")$values
    declaration <- omicBatchDeclaration(d$design, "group")
    inputs <- list(scale = "log2_median", group_column = "group", assays = list(proteins = list(values = d$values, design = d$design, units = NULL, offset = 0)))
    if (isTRUE(s$request_only)) {
        timed(size, "request: before, shuffle, two variants (no limit)", function() {
            product <- buildRuvDiagnosticsProduct("before", "shuffle", inputs, control_ids = d$controls, requested = TRUE)
            list(status = paste(vapply(product$assays$proteins[c("d3", "d3_batch", "d4")], function(x) as.character(x$status %||% "absent"), ""), collapse = ","))
        })
        rm(d, scaled, inputs)
        next
    }
    timed(size, "D1", function() ruvDiagD1(d$group, d$batch, declaration))
    timed(size, "D2", function() ruvDiagD2(scaled, d$group, d$batch, declaration))
    timed(size, "D5", function() ruvDiagD5(scaled, d$group, d$controls))
    timed(size, "request: before, cheap", function() { buildRuvDiagnosticsProduct("before", "cheap", inputs, control_ids = d$controls); list(status = "ok") })
    estimate <- timed(size, sprintf("estimate, %d shuffles", s$shuffles), function() estimateRuvFactorCount(scaled, d$group, permutations = s$shuffles))
    estimate_batch <- timed(size, sprintf("estimate, batch removed, %d shuffles", s$shuffles),
        function() estimateRuvFactorCount(scaled, d$group, permutations = s$shuffles, additional_term = d$batch))
    d3 <- if (!is.null(estimate)) timed(size, "D3 beside its estimate", function() ruvDiagD3(scaled, d$group, estimate = estimate))
    if (!is.null(estimate_batch)) timed(size, "D3, batch removed, beside its estimate", function() ruvDiagD3(scaled, d$group, additional_term = d$batch, estimate = estimate_batch))
    if (!is.null(d3) && identical(d3$status, "ok")) {
        timed(size, "D4", function() ruvDiagD4(d3, d$group, list(batch = d$batch), colnames(scaled)))
    }
    if (identical(s$shuffles, 200L)) {
        timed(size, "request: before, shuffle, two variants (no limit)", function() {
            product <- buildRuvDiagnosticsProduct("before", "shuffle", inputs, control_ids = d$controls, requested = TRUE)
            list(status = paste(vapply(product$assays$proteins[c("d3", "d3_batch", "d4")], function(x) as.character(x$status %||% "absent"), ""), collapse = ","))
        })
        timed(size, "request: before, shuffle, automatic (size limit, 300 s)", function() {
            product <- buildRuvDiagnosticsProduct("before", "shuffle", inputs, control_ids = d$controls)
            list(status = paste(vapply(product$assays$proteins[c("d3", "d3_batch", "d4")], function(x) as.character(x$status %||% "absent"), ""), collapse = ","))
        })
    } else {
        part <- function(step) { hit <- Filter(function(r) r$size == size && r$step == step, rows); if (length(hit)) hit[[1L]]$seconds else NA_real_ }
        scaled_seconds <- 10 * (part(sprintf("estimate, %d shuffles", s$shuffles)) + part(sprintf("estimate, batch removed, %d shuffles", s$shuffles))) +
            part("D3 beside its estimate") + part("D3, batch removed, beside its estimate") + part("D4")
        peaks <- vapply(Filter(function(r) r$size == size && grepl("estimate|D3|D4", r$step), rows), function(r) r$peak_mb, numeric(1L))
        record(size, "request: before, shuffle, two variants, scaled by 10", scaled_seconds, if (length(peaks)) max(peaks) else NA_real_, "scaled by 10",
            "10 x the two 20-shuffle estimates + D3, D3 with the batch removed, D4; not a measurement of 200 shuffles")
    }
    # after a run: two factors (the leading patterns of all features) in the model, and the split of the controls
    terms <- if (!is.null(d3) && identical(d3$status, "ok")) {
        w <- d3$internal$scores[, 1:2, drop = FALSE]
        dimnames(w) <- list(colnames(scaled), c("W1", "W2"))
        w
    }
    if (!is.null(terms)) timed(size, "D7, two factors", function() ruvDiagD7(d$values, d$group, terms))
    kernel <- ruvDiagD8Kernel(d$values, ruvDiagIndicators(d$group), 2L)
    timed(size, "D8, two factors, 50 controls", function() ruvDiagD8(d$values, d$group, d$controls, 2L, kernel))
    rm(d, scaled, inputs, estimate, estimate_batch, d3, terms, kernel)
}
cat("k316 timing finished\n")
